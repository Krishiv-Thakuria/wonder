"""Compare the predicted shape of the failing CM Draconis visit across all starting states."""

from cmelliptic import (
    np,
    source,
    write,
    j,
    stars,
    evaluator,
    calibration,
    loss,
    baseline,
    trends,
    param,
    p,
)
from cmjoint import e
from scipy.ndimage import label


def run():
    full = j.data("sap", 6)
    a = full[full[:, 4] == 26]
    base = loss(baseline(a))
    ref = trends(a)
    origin = e - 11 * p
    u = np.arange(-13 * 60, 12 * 60 + 1)
    t = np.c_[origin + u / 1440]
    catalog = source("cmelliptic.csv")
    out = []
    profiles = []
    edges = []
    for omit in ["16-26-86", "26", "none"]:
        for b in stars:
            light = calibration(
                b, [] if omit == "none" else list(map(int, omit.split("-")))
            )
            sample = evaluator(b, a, light, 7)
            curve = evaluator(b, t, light, 7)
            for model in ["low", "shape"]:
                solutions = [
                    r
                    for r in catalog
                    if (r["omit"], r["geometry"], r["model"]) == (omit, b.name, model)
                ]
                best = max(solutions, key=lambda v: float(v["penalized"]))
                for r in solutions:
                    q = np.array([float(r[k]) for k in param])
                    y = sample(q, True)
                    gain = base - loss(ref(y.sum(0)))
                    f = curve(q, True)
                    tag = dict(
                        omit=omit,
                        geometry=b.name,
                        model=model,
                        seed=r["seed"],
                        best=int(r is best),
                    )
                    out.append(
                        dict(
                            **tag,
                            train=r["penalized"],
                            delta=float(best["penalized"]) - float(r["penalized"]),
                            first=gain[a[:, 5] == 0].sum(),
                            second=gain[a[:, 5] == 1].sum(),
                            total=gain.sum(),
                            minutes_a=sum(f[0] >= 700),
                            minutes_b=sum(f[1] >= 700),
                        )
                    )
                    if r is not best:
                        continue
                    for star, v in enumerate(f, 1):
                        ids, n = label(v >= 700)
                        for i in range(1, n + 1):
                            times = u[ids == i]
                            edges.append(
                                dict(
                                    **tag,
                                    star=star,
                                    first=times.min(),
                                    last=times.max(),
                                    duration=len(times),
                                    peak=v[ids == i].max(),
                                )
                            )
                    for i in range(0, len(u), 2):
                        profiles.append(dict(**tag, minute=u[i], a=f[0, i], b=f[1, i]))
    write("cmbranch.csv", out)
    write("cmbranchedges.csv", edges)
    write("cmbranchlight.csv", profiles)
    for skip in ["16-26-86", "26", "none"]:
        q = [r for r in out if r["omit"] == skip]
        for f in ["total", "first", "second", "minutes_a", "minutes_b"]:
            a = np.array([r[f] for r in q])
            print(skip, f, len(a), sum(a > 0), np.round([min(a), max(a)], 2))


if __name__ == "__main__":
    run()
