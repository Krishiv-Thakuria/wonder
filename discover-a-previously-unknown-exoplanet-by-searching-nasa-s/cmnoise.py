"""How sensitive are the held double transits to time-correlated stellar variability?"""

from cmelliptic import j, np, stars, source, write, evaluator, calibration, param
from cmrace import sets
from cmshape import array, initial, losses
from cmjoint import e, p, ep, pb, series, blocks, load
from scipy.optimize import nnls
from scipy.stats import median_abs_deviation as mad
from scipy.linalg import cho_factor, cho_solve
from scipy.ndimage import median_filter
from pathlib import Path

scales = np.array([4.0, 20.0, 90.0, 360.0])
timing = np.arange(-805.0, 745.0, 0.33)
methods = ["flat", "correlated", "guarded"]


def curves(s, mid):
    t = mid + timing / 1440.0
    if s == 26:
        bank = source("cmelliptic.csv")
        for star in stars:
            f = evaluator(star, t[:, None], calibration(star, [26]), 7)
            for model in ["low", "shape"]:
                choice = max(
                    (
                        v
                        for v in bank
                        if (v["geometry"], v["model"], v["omit"])
                        == (star.name, model, "26")
                    ),
                    key=lambda v: float(v["penalized"]),
                )
                yield star.name + "_" + model, f(array(choice, param), True).sum(0)
    else:
        r = next(v for v in source("cmrace_sap6.csv") if v["model"] == "forward")
        q = array(r, [f"x{i}" for i in range(7)])
        state = initial(1, q[:6], 0.075)
        sub = t[:, None] + np.arange(-3, 4) * 2 / 7 / 1440
        yield (
            "early",
            losses(sub.ravel(), state, q[6]).sum(0).reshape(len(t), 7).mean(1),
        )


def readobs(s):
    if s == 56:
        return load(
            next(r["name"] for r in source("cmdra_files.csv") if int(r["sector"]) == s)
        )
    return series(s)[:2]


def valid(t):
    return abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047 + 1 / 1440


def correlation(dt):
    u = np.sqrt(3) * np.asarray(dt)[..., None] / scales
    return (1 + u) * np.exp(-u)


def kernel(s, t, y, mid):
    use = (abs(t - mid) > 0.72) & valid(t)
    a = t[use]
    x = y[use]
    lags = np.array(
        [
            2.0,
            4.0,
            6.0,
            10.0,
            16.0,
            26.0,
            40.0,
            60.0,
            90.0,
            120.0,
            180.0,
            240.0,
            330.0,
            420.0,
        ]
    )
    rates = []
    counts = []
    for d in lags:
        u = a + d / 1440
        hi = a.searchsorted(u - 1.0 / 1440)
        ok = (hi < len(a)) & (abs(a[hi.clip(max=len(a) - 1)] - u) < 1.0 / 1440)
        v = x[hi[ok]] - x[ok]
        assert len(v) > 200
        rates.append(0.5 * mad(v, scale="normal") ** 2)
        counts.append(len(v))
    design = np.column_stack([np.ones(len(lags)), 1 - correlation(lags)])
    obs = np.array(rates)
    weights, _ = nnls(design / obs[:, None], np.ones(len(obs)))
    weights[0] = max(weights[0], 0.1 * obs[0])
    fits = design @ weights
    rows = [
        dict(
            sector=s,
            lag=d,
            pairs=n,
            observed=v,
            predicted=f,
            white=weights[0],
            a4=weights[1],
            a20=weights[2],
            a90=weights[3],
            a360=weights[4],
        )
        for d, n, v, f in zip(lags, counts, obs, fits)
    ]
    return weights, obs[0], rows


def matched(dt, y, profile, w, white):
    design = np.column_stack([np.ones(len(dt)), (dt - dt.mean()) / 240])
    y = y - np.median(y)
    clipped = y.copy()
    med = median_filter(y, size=15, mode="nearest")
    bad = abs(y - med) > 5 * np.sqrt(white)
    clipped[bad] = med[bad]
    z = np.column_stack([y, clipped])
    results = []
    dist = abs(dt[:, None] - dt[None, :])
    C = correlation(dist) @ w[1:] + np.eye(len(dt)) * w[0]
    factors = cho_factor(C)
    for label in ["flat", "correlated"]:
        m = np.column_stack([design, profile])
        a = m / white if label == "flat" else cho_solve(factors, m)
        # Inverse-covariance products after fitting the same two nuisance columns.
        Q = a[:, 2:] - a[:, :2] @ np.linalg.solve(
            design.T @ a[:, :2], design.T @ a[:, 2:]
        )
        I = np.sum(profile * Q, axis=0)
        num = -Q.T @ z
        for name, j0 in (
            [("flat", 0)] if label == "flat" else [("correlated", 0), ("guarded", 1)]
        ):
            for k in range(len(I)):
                results.append((name, k, I[k], num[k, j0], int(bad.sum())))
    return results


def score(s):
    t, y = readobs(s)
    y = y[:, 1]
    mid = e + p * round((np.median(t) - e) / p)
    cycle = (
        19
        if s == 56
        else int(
            next(r for r in source("cmwindow.csv") if int(r["sector"]) == s)["cycle"]
        )
    )
    assert np.isclose(mid, e + cycle * p)
    model = list(curves(s, mid))
    w, white, variogram = kernel(s, t, y, mid)
    out = []
    for n in range(-23, 24):
        x = (t - mid - n * pb) * 1440.0
        good = valid(t)
        if n and np.any((abs(x) < 13 * 60) & (abs(t - mid) < 0.48)):
            continue
        records = []
        for side, (lo, hi) in enumerate(blocks(s)):
            use = (x >= lo * 60) & (x <= hi * 60) & good
            if sum(use) < 35:
                break
            u = x[use]
            prof = np.column_stack([np.interp(u, timing, h) for name, h in model])
            for method, k, info, num, bad in matched(u, y[use], prof, w, white):
                records.append(
                    dict(
                        sector=s,
                        shift=n,
                        part=side,
                        name=model[k][0],
                        method=method,
                        n=len(u),
                        outlier=bad,
                        info=info,
                        num=num,
                        gain=2 * num - info,
                        scale=num / max(1.0e-9, info),
                    )
                )
        if len(records) == 2 * len(model) * len(methods):
            out += records
    assert any(r["shift"] == 0 for r in out)
    return out, variogram


def run():
    records = []
    noise = []
    for s in [26] + sets["test"] + [56, 86]:
        loc = Path("noiseblocks")
        loc.mkdir(exist_ok=True)
        a, b = [str(loc / (str(s) + x + ".csv")) for x in ["_test", "_var"]]
        if not (Path(a).exists() and Path(b).exists()):
            ob, var = score(s)
            write(a, ob)
            write(b, var)
        records += source(a)
        noise += source(b)
        print(s, len(records), flush=True)
    write("cmnoiserows.csv", records)
    write("cmnoisevariogram.csv", noise)


if __name__ == "__main__":
    run()
