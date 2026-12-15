"""Project a dense bank of circular planet velocities onto HIRES times after nuisance removal."""

import sys
from collections import defaultdict

from scipy.optimize import minimize_scalar

from legdata import Path, np, read, write

low, high = 1.45, 80.0


def groups(name):
    x = defaultdict(list)
    for r in read(name):
        x[r["name"]].append(r)
    return x


def known(prior):
    return [
        float(r["period"])
        for r in prior
        if r["status"] == "K" and low <= float(r["period"]) <= high
    ]


def basis(t, prior, activity=None):
    span = np.ptp(t)
    x = (t - t.mean()) / span
    cols = [np.ones(len(t)), x, x * x]
    if activity is not None:
        a = activity - np.nanmedian(activity)
        scale = max(1.0e-6, np.nanmedian(abs(a)) * 1.4826)
        cols.append(np.nan_to_num(np.clip(a / scale, -5, 5)))
    for r in prior:
        p = float(r["period"])
        if p > 3 * span:
            continue
        for harmonic in [1, 2] if r["status"] in ("K", "S", "C") and p >= 10 else [1]:
            arg = 2 * np.pi * (harmonic / p) * t
            cols.extend([np.cos(arg), np.sin(arg)])
    return np.column_stack(cols)


def orth(x):
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, s > s[0] * 1.0e-6]


def project(x, q):
    return x - q @ (q.T @ x)


def sample(rows, prior, inst="j", activity=True):
    t, y, err, s = np.array(
        [[r[c] or "nan" for c in ["t", "rv", "err", "activity"]] for r in rows], float
    ).T
    assert np.all(np.diff(t) > 0) and np.isfinite(t + y + err).all()
    w = 1 / np.hypot(err, 1.5 if inst == "j" else 2.0)
    x = basis(t, prior, s if inst == "j" and activity else None)
    # Downweight outliers only against the no-extra-planet model, before any search.
    w0 = w.copy()
    for _ in range(3):
        q = orth(w[:, None] * x)
        r = project(w * y, q) / w * w0
        scale = max(1.0, np.median(abs(r - np.median(r))) * 1.4826)
        w = w0 * np.minimum(1.0, 4.5 * scale / np.maximum(abs(r), 1.0e-10))
    q = orth(w[:, None] * x)
    assert len(y) - q.shape[1] >= 10
    return t, w, q, project(w * y, q), s


def bank(data, f):
    t, w, q, r, s = data
    theta = 2 * np.pi * t[:, None] * np.atleast_1d(f)
    a = project(w[:, None] * np.cos(theta), q)
    b = project(w[:, None] * np.sin(theta), q)

    def dot(x, y):
        return np.einsum("ij,ij->j", x, y)

    aa, bb, ab = dot(a, a), dot(b, b), dot(a, b)
    det = aa * bb - ab**2
    ok = det > 1.0e-6 * w.dot(w) ** 2
    det = np.where(ok, det, np.inf)
    u, v = r @ a, r @ b
    c = (bb * u - ab * v) / det
    d = (aa * v - ab * u) / det
    return (c * u + d * v) / (r @ r), c, d


def diagnostics(data, p, c, d):
    t, w, q, r, s = data
    th = 2 * np.pi * t / p
    g = project(w * (c * np.cos(th) + d * np.sin(th)), q)
    u = g * r
    seasons = np.floor(t / 365.25).astype(int)
    year = np.bincount(seasons - seasons.min(), weights=u)
    # Search for the same period in the activity indicator, excluding missing nights.
    keep = np.isfinite(s)
    if sum(keep) > 15:
        x = t[keep]
        score = bank(
            (
                x,
                np.ones(len(x)),
                orth(basis(x, [])),
                project(s[keep], orth(basis(x, []))),
                s[keep],
            ),
            1 / p,
        )[0][0]
    else:
        score = np.nan
    return dict(
        years=int(sum(year > 0)),
        after_best=(u.sum() - year.max()) / u.sum(),
        activity_power=score,
    )


def scan(rows, prior, control=False):
    old = [
        r
        for r in prior
        if not (control and r["status"] == "K" and low <= float(r["period"]) <= high)
    ]
    data = sample(rows, old)
    t = data[0]
    step = 1 / (8 * np.ptp(t))
    f = np.arange(1 / high, 1 / low, step)
    power = np.concatenate(
        [bank(data, f[j : j + 2048])[0] for j in range(0, len(f), 2048)]
    )
    ids = np.flatnonzero(
        (power >= np.r_[-1, power[:-1]]) & (power > np.r_[power[1:], -1])
    )
    fixed = np.array([n / float(r["period"]) for r in old for n in (0.5, 1, 2, 3)])
    best = []
    for i in ids[np.argsort(-power[ids], kind="stable")]:
        if np.any(np.abs(f[i] - fixed) < np.maximum(8 * step, 0.002 * f[i])):
            continue
        if any(
            abs(1 / a["period"] - f[i]) < max(16 * step, 0.002 * f[i]) for a in best
        ):
            continue
        ans = minimize_scalar(
            lambda h: -bank(data, h)[0][0],
            bounds=(max(f[i] - step, 1 / high), min(f[i] + step, 1 / low)),
            method="bounded",
            options={"xatol": 1.0e-12},
        )
        h = ans.x
        if np.any(np.abs(h - fixed) < np.maximum(8 * step, 0.002 * h)):
            continue
        z, c, d = [x[0] for x in bank(data, h)]
        p = 1 / h
        best.append(
            dict(
                name=rows[0]["name"],
                rank=len(best) + 1,
                period=p,
                cos=c,
                sin=d,
                amplitude=np.hypot(c, d),
                power=z,
                n=len(rows),
                df=len(rows) - data[2].shape[1] - 2,
                **diagnostics(data, p, c, d),
            )
        )
        if len(best) == 4:
            break
    assert len(best) == 4
    return best


def run():
    stars = read("legstars.csv")
    obs, prior = groups("legj.csv"), groups("legprior.csv")
    mode = "legctrl" if "--controls" in sys.argv else "leg"
    probes = mode == "legctrl"
    out = []
    folder = Path(mode + "cache")
    folder.mkdir(exist_ok=True)
    for v in stars:
        name = v["name"]
        if probes and not known(prior[name]):
            continue
        path = folder / (name + ".csv")
        if not path.exists():
            z = scan(obs[name], prior[name], probes)
            write(path, z)
        z = read(path)
        out.extend(z)
        print(name, z[0]["period"], round(float(z[0]["power"]), 4), flush=True)
    write(mode + "pred.csv", out)


if __name__ == "__main__":
    run()
