"""Fixed orbit comparison on CM Dra S56. Run only after the fast-cadence predictions are frozen."""

from cmshape import array, statekeys, losses, source, write, np, residual, loss
from cmwindow import ep, pb, read, base, load
from cmdra import collect, cache
from scipy.stats import median_abs_deviation as mad


def score(t, y, r, n, center, star, channel):
    dx = (t - center - n * pb) * 1440
    ok = (abs(dx) <= 130) & (abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047)
    if ok.sum() < 55:
        return
    v = t[ok]
    a = y[ok]
    x = dx[ok]
    fine = (v[:, None] + np.arange(-2, 3) / 3600).ravel() - n * pb
    pred = (
        losses(fine, array(r, statekeys), float(r["earth"]))
        .sum(0)
        .reshape((-1, 5))
        .mean(1)
    )
    inside = pred > 800
    off = (pred < 1) & (abs(x) > 41)
    if inside.sum() < 14 or off.sum() < 28:
        return
    scale = mad(np.diff(a), scale="normal") / np.sqrt(2)
    j = np.zeros(len(a), int)

    def merit(z):
        return loss(residual(x / 80, a + z, scale, j)).sum()

    improvement = merit(0) - merit(pred)
    X = np.array([np.ones(len(x)), x / 80]).T
    good = off.copy()
    for k in range(3):
        detrend = a - X @ np.linalg.lstsq(X[good], a[good], rcond=None)[0]
        good = off & (abs(detrend) < 4.5 * scale)
    if good.sum() < 20:
        return
    d = -np.mean(detrend[inside])
    record = dict(
        shift=n,
        star=star,
        key=channel,
        mid=center + n * pb,
        inside=inside.sum(),
        before=sum(good & (x < 0)),
        after=sum(good & (x > 0)),
        depth=d,
        prediction=np.mean(pred[inside]),
        gain=improvement,
    )
    return record, [
        dict(star=star, key=channel, dt=x0, ppm=z0, model=-m0)
        for x0, z0, m0 in zip(x, detrend, pred)
    ]


def run():
    file = next(
        v["name"] for v in read(base / "cmdra_files.csv") if int(v["sector"]) == 56
    )
    cache.mkdir(exist_ok=True)
    sha, n = collect(file)
    print(file, sha, n, flush=True)
    t, y = load(file)
    r = next(v for v in source("cmshape.csv") if v["key"] == "sap" and v["way"] == "1")
    events = [
        v
        for v in source("cmforecast.csv")
        if v["key"] == "sap" and v["way"] == "1" and v["cycle"] == "19"
    ]
    assert len(events) == 2
    out = []
    traces = []
    for j in range(-23, 24):
        for event in events:
            for k, channel in enumerate(["pdc", "sap"]):
                q = score(
                    t, y[:, k], r, j, float(event["peak"]), int(event["star"]), channel
                )
                if q is not None:
                    a, z = q
                    out.append(dict(sha=sha, **a))
                    if j == 0:
                        traces += z
    if out:
        write("cmreserve.csv", out)
    if traces:
        write("cmreserve_flux.csv", traces)
    review(out)


def review(out):
    paired = {}
    good = []
    for j in sorted(set(int(v["shift"]) for v in out)):
        rows = [v for v in out if int(v["shift"]) == j]
        if len(rows) == 4:
            paired[j] = min(
                sum(float(v["gain"]) for v in rows if v["key"] == key)
                for key in ["sap", "pdc"]
            )
        if j == 0:
            good = [float(v["depth"]) > 0 and float(v["gain"]) > 0 for v in rows]
            for r in rows:
                print(
                    r["star"],
                    r["key"],
                    *[
                        round(float(r[k]), 2)
                        for k in [
                            "inside",
                            "before",
                            "after",
                            "depth",
                            "prediction",
                            "gain",
                        ]
                    ],
                )
    print("pairs", len(paired), "number passing individual checks", sum(good))
    if 0 in paired:
        rank = 1 + sum(q >= paired[0] for j, q in paired.items() if j)
        print(
            "central",
            paired[0],
            "rank",
            rank,
            "support",
            all(good) and len(paired) >= 8 and rank == 1,
        )
    else:
        print("Insufficient coverage")


if __name__ == "__main__":
    import sys

    if "--review" in sys.argv:
        review(source("cmreserve.csv"))
    else:
        run()
