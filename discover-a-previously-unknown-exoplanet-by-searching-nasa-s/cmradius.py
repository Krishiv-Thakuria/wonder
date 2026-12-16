"""Fit the occulting radius independently across each star on the later dates."""

from cmcrossing import (
    np,
    j,
    sets,
    stars,
    source,
    write,
    param,
    trajectory,
    profile,
    stellar_light,
    trends,
    baseline,
    loss,
    least_squares,
)


def measure(data, sol, b, light):
    q = np.array([float(sol[k]) for k in param])
    sub = 7
    d = trajectory(b, data, q, sub)
    out = []
    for skip in [0] + sets["test"]:
        m = data[:, 4] != skip
        a = data[m]
        z = d.reshape(2, len(data), sub)[:, m, :].reshape(2, -1)
        # Re-use projected distances. Recompute the occulted surface at each radius.
        base = loss(baseline(a)).sum()
        value = trends(a)

        def resid(r):
            h = profile(b, z, r, light).reshape(2, len(a), sub).mean(2)
            return value(h.sum(0))

        def gain(r):
            return base - loss(resid(r)).sum()

        fixed = q[-1]
        res = least_squares(
            resid,
            [fixed, fixed],
            bounds=([0.0, 0.0], [3.5, 3.5]),
            loss="soft_l1",
            f_scale=1.8,
        )
        u, v = res.x
        same = least_squares(
            resid, [fixed], bounds=(0, 3.5), loss="soft_l1", f_scale=1.8
        ).x[0]
        out.append(
            dict(
                geometry=b.name,
                group=sol["group"],
                omit=skip,
                trained=fixed,
                both=same,
                A=u,
                B=v,
                delta=u - v,
                gain_fixed=gain([fixed, fixed]),
                gain_same=gain([same, same]),
                gain_separate=gain([u, v]),
                gain_a=gain([fixed, 0.0]),
                gain_b=gain([0.0, fixed]),
                predict_a=gain([v, v]) - gain([0.0, v]),
                predict_b=gain([u, u]) - gain([u, 0.0]),
            )
        )
    return out


def main():
    full = j.data("sap", 6)
    a = full[np.isin(full[:, 4], sets["test"])]
    rows = []
    for b in stars:
        light = stellar_light(b)
        for sol in source("cmcrossing.csv"):
            if sol["geometry"] != b.name or sol["sample"] != "early":
                continue
            rec = measure(a, sol, b, light)
            r = rec[0]
            jack = np.array([v["delta"] for v in rec[1:]])
            print(
                b.name,
                sol["group"],
                *[
                    round(r[k], 3)
                    for k in [
                        "trained",
                        "both",
                        "A",
                        "B",
                        "delta",
                        "gain_fixed",
                        "gain_same",
                        "gain_separate",
                        "gain_a",
                        "gain_b",
                        "predict_a",
                        "predict_b",
                    ]
                ],
                round(np.std(jack) * np.sqrt(len(jack) - 1), 3),
                flush=True,
            )
            rows.extend(rec)
    write("cmradius.csv", rows)


if __name__ == "__main__":
    main()
