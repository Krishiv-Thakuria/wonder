"""Compare one frozen period and epoch on the first 62 fields with complete searches."""

from k1848 import source, np, pred, tic, write, SkyCoord
from insidejudge import targetlist, groups, series, parts, summarize, summ, bins


def comparison():
    stars = {}
    for r in source("all_raykois.csv"):
        stars[r["kepid"]] = SkyCoord(float(r["ra"]), float(r["dec"]), unit="deg")
    out = []
    curve = []
    # Fix a single period and phase everywhere, even though time stamps are barycentric.
    forecast = {k: float(pred[k]) for k in ["p", "e", "width"]}
    for b in (1, 2):
        names = {r["kic"]: r for r in targetlist(b)}
        by = [groups(b, label) for label in ("train", "check", "confirm")]
        for k, files in by[0].items():
            seq = []
            for stage in by:
                seq += series(stage[k], names[k])
            a, q = parts(seq, forecast, 1)
            z = summ(a)
            avg = summarize(a)
            assert abs(z[0] - avg["stat"]) < 1e-8
            out.append(
                dict(
                    kic=k,
                    dist_deg=stars[tic].separation(stars[k]).deg,
                    **avg,
                    peak=z.max(),
                    above=(z >= z[0]).sum(),
                    best_phase=z.argmax() / bins,
                )
            )
            if k == tic:
                for j, u in enumerate(z):
                    curve.append(dict(phase=j / bins, stat=u))
    out.sort(key=lambda r: r["dist_deg"])
    for r in out[:4]:
        print(
            r["kic"],
            np.round(
                [
                    r[key]
                    for key in ("dist_deg", "stat", "depth", "sap", "peak", "above")
                ],
                3,
            ),
        )
    control = np.array([r["stat"] for r in out[1:]])
    print(
        "others",
        len(control),
        np.round(np.percentile(control, [0, 25, 50, 75, 100]), 3),
        np.mean(control),
        sum(control > 0),
    )
    write("k1848field.csv", out)
    write("k1848phase.csv", curve)


if __name__ == "__main__":
    comparison()
