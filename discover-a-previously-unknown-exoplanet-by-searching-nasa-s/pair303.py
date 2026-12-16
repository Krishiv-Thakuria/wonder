"""Explain simultaneous dim and bright forecasts toward TIC 30313682 using discovery data only."""

from pairwaves import np, raw, systems, write, param, sinus, fit
from paircheck import prepare, compare, model
from pathlib import Path
import csv


def run():
    stars, pred, _ = param(6)
    tic = "30313682"
    v = next(v for v in systems(6) if v["tic"] == tic)
    g = stars[tic]
    clocks = [r for r in pred if r["tic"] == tic and r["kind"] == "fixed"]
    check = list(csv.DictReader(Path("pairheld6.csv").open()))
    # Exclude the two top forecasts of each sign and the clocks nearest 26, 28, 35 and 40 d.
    avoid = [
        r
        for r in clocks
        if int(r["rank"]) <= 2
        or min(abs(float(r["p"]) - p) for p in (26, 28, 35.5, 40)) < 0.5
    ]
    data = []
    for s, t, y in raw(v, "train"):
        phase = abs(((t - g["ep"]) / g["pb"] + 0.25) % 0.5 - 0.25)
        keep = phase > 0.067
        keep &= (abs(y - np.median(y[keep], axis=0)) < 18000).all(1)
        t, y = t[keep], y[keep]
        group = np.rint(t * 144).astype(int)
        _, i, n = np.unique(group, return_index=True, return_counts=True)

        def mean(f):
            return (np.add.reduceat(f, i) / n)[n >= 3]

        x = mean(t)
        flux = np.column_stack([mean(z) for z in y.T])
        dist = []
        for r in avoid:
            p, e = float(r["p"]), float(r["e"])
            dist.append(abs((x - e + p / 2) % p - p / 2))
        data.append((s, "train", x, flux, np.min(dist, axis=0)))
    obs = raw(v, "test")
    out = []
    modes = []
    for count in [0, 1, 4, 10]:
        if count:
            origin, freq, coef = fit(
                data,
                g["pb"],
                0.15,
                float(avoid[0]["p"]),
                0.4,
                nmodes=count,
                training=True,
            )
            for k, f in enumerate(freq):
                a, b = coef[2 * k : 2 * k + 2]
                modes.append(
                    dict(
                        n=count,
                        origin=origin,
                        **f,
                        sin1=a[0],
                        sin2=a[1],
                        cos1=b[0],
                        cos2=b[1],
                    )
                )
            print(count, freq[0], flush=True)
            series = [
                (
                    s,
                    t,
                    y
                    - np.column_stack([sinus(t - origin, f["frequency"]) for f in freq])
                    @ coef,
                )
                for s, t, y in obs
            ]
        else:
            series = obs
        fresh, _ = prepare(v, g, series)
        for r in clocks:
            prev = next(
                u
                for u in check
                if all(r[k] == u[k] for k in ["tic", "kind", "rank", "sign"])
            )
            result, events, _ = compare(fresh, model(g, "fixed"), r, None)
            if count == 0:
                assert abs(float(prev["score"]) - result["score"]) < 1e-6
            row = dict(
                n=count,
                sign=r["sign"],
                rank=r["rank"],
                p=r["p"],
                passed=prev["passed"],
                before=prev["score"],
                score=result["score"],
                positive=result["positive"],
                cycles=float(r["p"]) * freq[0]["frequency"] if count else "",
            )
            out.append(row)
            if prev["passed"] == "1" or (
                r["sign"] == "1" and float(prev["score"]) >= 6
            ):
                print(
                    count,
                    r["sign"],
                    r["rank"],
                    round(result["score"], 2),
                    round(row["cycles"] or 0, 4),
                    flush=True,
                )
    write("pair303.csv", out)
    write("pair303modes.csv", modes)


if __name__ == "__main__":
    run()
