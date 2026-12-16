"""Fit a single massless-body trajectory directly to the short pairs in CM Dra."""

from cmdynamics import (
    np,
    initial,
    sky,
    pair,
    ratio,
    inc,
    rad,
    re,
    ab,
    source,
    write,
    least_squares,
    time,
    sys,
    e,
    p,
    trajectory,
    t0,
)
from model6257 import occult
from scipy.stats import median_abs_deviation as mad

param = ["dt", "dp", "k", "h", "iz", "ix", "earth"]
statekeys = ["x", "y", "z", "vx", "vy", "vz"]


def array(row, names):
    return np.array([float(row[k]) for k in names])


def physical(t, vec, h=0.075):
    x, z = pair(t)
    x = x * ab
    y = z * ab * np.cos(inc)
    xp, yp, zp = sky(t, vec, h).T
    return np.array(
        [
            np.hypot(xp + (1 - 2 * j) * ratio[j] * x, yp + (1 - 2 * j) * ratio[j] * y)
            / rad[j]
            for j in (0, 1)
        ]
    ) + 100 * (zp < 0)


def losses(t, vec, size, h=0.075, ld=0.45):
    gap = physical(t, vec, h)
    return np.array(
        [
            L * 1.0e6 * occult(g, size * re / r, ld, 0.0)
            for L, g, r in zip([0.545, 0.455], gap, rad)
        ]
    )


def residual(t, y, a, bins):
    # Fit an independent linear trend in every segment, soft weighting outliers.
    def total(x):
        return np.bincount(bins, weights=x)

    w = np.ones(len(t))
    r = y
    for j in range(4):
        c = total(w)
        d = total(w * t)
        h = total(w * t * t)
        v = total(w * y)
        z = total(w * t * y)
        denom = c * h - d * d
        base = (v * h - z * d) / denom
        slope = (c * z - d * v) / denom
        r = (y - base[bins] - slope[bins] * t) / a
        w = 1 / np.sqrt(1 + (r / 1.8) ** 2)
    return r


def short(key):
    dat = source("cmresid.csv")
    windows = []
    for k, row in enumerate(source("cmwindow.csv")):
        if int(row["sector"]) == 15 or float(row["minutes"]) > 95:
            continue
        a = [
            v for v in dat if v["center"] == row["center"] and v["star"] == row["star"]
        ]
        t, y = np.array([[float(r["offset"]), float(r[key])] for r in a]).T
        sig = mad(np.diff(y), scale="normal") / np.sqrt(2)
        windows.extend(
            [
                (
                    float(row["center"]) + x / 1440,
                    x / 80,
                    z,
                    sig,
                    int(row["sector"]),
                    int(row["star"]),
                    k,
                )
                for x, z in zip(t, y)
            ]
        )
    return np.array(windows)


def objective(data, way, ld=0.45, step=0.075, sub=3):
    t, x, y, sig, sector, star, group = data.T
    bins = np.unique(group, return_inverse=True)[1]
    shifts = ((np.arange(sub) + 0.5) / sub - 0.5) * 2
    times = (t[:, None] + shifts / 1440).ravel()

    def model(pars):
        vec = initial(way, pars[:6], step)
        z = losses(times, vec, pars[6], step, ld)
        return z.sum(0).reshape((len(t), sub)).mean(1)

    def obj(pars):
        return residual(x, y + model(pars), sig, bins)

    base = residual(x, y, sig, bins)
    return obj, model, base


def loss(q):
    return 2 * 1.8**2 * (np.sqrt(1 + (q / 1.8) ** 2) - 1)


def fit(data, way, start, keep=None, ld=0.45, step=0.075, nfev=48):
    obj, model, base = objective(data, way, ld, step)
    bounds = np.array(
        [[-140, -5, -0.07, -0.07, -1.5, -1.5, 0.5], [140, 5, 0.07, 0.07, 1.5, 1.5, 3.0]]
    )
    scale = np.array([12, 0.45, 0.008, 0.008, 0.3, 0.3, 0.35])
    if keep is None:
        keep = np.arange(7)

    def fill(x):
        q = start.copy()
        q[keep] = x
        return q

    def f(x):
        return obj(fill(x))

    # Use an absolute perturbation in each variable to keep the differencing
    # larger than integration roundoff at a zero-valued coordinate.
    def jac(x):
        y = f(x)
        delta = scale[keep] * 1.0e-4
        return np.array([(f(x + h) - y) / v for h, v in zip(np.diag(delta), delta)]).T

    tic = time.monotonic()
    r = least_squares(
        f,
        start[keep],
        jac=jac,
        bounds=bounds[:, keep],
        loss="soft_l1",
        f_scale=1.8,
        x_scale=scale[keep],
        max_nfev=nfev,
        ftol=1e-6,
    )
    pars = fill(r.x)
    gain = (loss(base) - loss(r.fun)).sum()
    print(
        "fit",
        way,
        np.round(pars, 6),
        round(gain, 3),
        r.nfev,
        round(time.monotonic() - tic, 1),
        flush=True,
    )
    return pars, gain, r.nfev


def starts(key, way):
    a = [
        v for v in source("cmdynamics.csv") if v["key"] == key and int(v["way"]) == way
    ]
    for j, iz, ix in [
        (1, 0.47, 0.0),
        (0, -0.45, 0.0),
        (1, -0.55, 0.3),
        (0, 0.36, -0.35),
    ]:
        yield np.r_[array(a[j], param[:4]), iz, ix, 1.55]


def run():
    out = []
    selected = []
    parts = []
    for key in ["sap", "pdc"]:
        data = short(key)
        for way in [1, -1]:
            print(key, way, flush=True)
            trials = []
            for i, q in enumerate(starts(key, way)):
                pars, g, n = fit(data, way, q)
                s = initial(way, pars[:6])
                record = dict(
                    key=key,
                    way=way,
                    seed=i,
                    gain=g,
                    nfev=n,
                    **dict(zip(param, pars)),
                    **dict(zip(statekeys, s)),
                )
                out.append(record)
                trials.append(record)
                write("cmshape_all.csv", out)
            best = max(trials, key=lambda r: r["gain"])
            selected.append(best)
            obj, model, base = objective(data, way)
            lossmodel = model(array(best, param))
            res = obj(array(best, param))
            for tag in np.unique(data[:, -1]):
                ok = data[:, -1] == tag
                st = data[ok][0]
                parts.append(
                    dict(
                        key=key,
                        way=way,
                        sector=int(st[4]),
                        star=int(st[5]),
                        gain=(loss(base[ok]) - loss(res[ok])).sum(),
                        n=ok.sum(),
                        peak=lossmodel[ok].max(),
                    )
                )
        write("cmshape.csv", selected)
        write("cmshape_parts.csv", parts)


if __name__ == "__main__":
    run()
