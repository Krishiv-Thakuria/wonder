"""Physical test conditional on TOI-1630 hosting the 4.57378-day transit."""

import numpy as np
import physical1438 as model
from physical1438 import R_sun, R_earth, au, minimize
from motion import loadfile
from companions import product
from source1630 import fs, p, e, masks, write
from scipy.linalg import qr
from scipy.stats import median_abs_deviation
import sys

model.P = p
origin = 165  # Relative to the local reference epoch at BTJD 1957.5759153


def windows():
    out = []
    for f in fs:
        product(f)
        s, a = loadfile(f)
        for period, epoch, h in masks:
            a = a[abs((a[:, 0] - epoch + period / 2) % period - period / 2) > 0.125]
        t = a[:, 0]
        for n in np.unique(np.rint((t - e) / p)):
            dt = t - e - n * p
            use = abs(dt) < 0.225
            x = dt[use]
            if min(sum(x < -0.095), sum(x > 0.095), sum(abs(x) < 0.03)) < 22:
                continue
            y = a[use, 1:3]
            u, v = a[use, 5:7].T
            X = np.column_stack([np.ones(len(x)), x, u, v])
            good = np.ones(len(x), bool)
            for _ in range(3):
                res = y - X @ np.linalg.lstsq(X[good], y[good], rcond=None)[0]
                sigma = median_abs_deviation(res[good], axis=0, scale="normal")
                good &= (abs(res) < 6 * sigma).all(1)
            b = qr(X[good], mode="economic")[0]
            out.append((s, n, x[good] * 1440, y[good] - b @ (b.T @ y[good]), b, sigma))
    return out


def fit(data, col, rep=0):
    rng = np.random.default_rng(416301 + rep)
    keys, idx = np.unique([v[0] for v in data], return_inverse=True)
    m, r, T, u, v = 0.95, 0.83, 5504.0, 0.40, 0.20
    w = np.ones(len(keys))
    if rep:
        w = rng.multinomial(len(keys), w / len(keys))
        m, r, T, u, v = rng.normal([m, r, T, u, v], [0.13, 0.04, 130, 0.05, 0.05])
    # Factor the nuisance projection once. Refit the line and two pointing terms at every trial.
    ids = np.concatenate([np.full(len(vv[2]), j) for j, vv in enumerate(data)])
    wt = np.array([w[k] / a[5][col] ** 2 for k, a in zip(idx, data)])
    B = np.vstack([a[4] for a in data])
    y = np.hstack([a[3][:, col] for a in data])
    cycle = np.array([a[1] for a in data])[ids]
    times = np.hstack([a[2] for a in data])

    def cost(q):
        mid, drift, b2, k = q
        time, loss, _, _ = model.profile(m, r, u, v, b2, k / 100.0)
        z = np.interp(
            abs(times - mid - drift * (cycle - origin) / 200), time, loss, right=0.0
        )
        chi = np.bincount(ids, z * (2 * y + z))
        for basis in B.T:
            chi -= np.bincount(ids, basis * z) ** 2
        return np.dot(wt, chi)

    sols = []
    for initial in [0.1, 0.65]:
        sol = minimize(
            cost,
            [0.0, 0.0, initial, 1.2],
            method="L-BFGS-B",
            bounds=[(-35, 35), (-30, 30), (0, 0.96), (0.25, 3.5)],
            options={"eps": 1e-5},
        )
        sols.append(sol)
    a = min(sols, key=lambda x: x.fun)
    fallback = int(not a.success)
    if fallback:
        a = minimize(
            cost,
            a.x,
            method="Nelder-Mead",
            bounds=[(-35, 35), (-30, 30), (0, 0.96), (0.25, 3.5)],
            options={"maxiter": 2500, "xatol": 1e-5, "fatol": 1e-7},
        )
    mid, drift, b2, k = a.x
    dt, loss, hours, ar = model.profile(m, r, u, v, b2, k / 100.0)
    return dict(
        product=["raw", "corrected"][col],
        rep=rep,
        period=p + drift / 200 / 1440,
        btjd=e + p * origin + mid / 1440,
        impact=np.sqrt(b2),
        radius_earth=r * k / 100 * R_sun.value / R_earth.value,
        peak_ppm=loss[0],
        hours=hours,
        a_au=ar * r * R_sun.value / au.value,
        temp=T / np.sqrt(2 * ar),
        improvement=-a.fun,
        success=int(a.success),
        fallback=fallback,
    )


if __name__ == "__main__":
    data = windows()
    print(len(data), len(set(v[0] for v in data)), flush=True)
    rows = [fit(data, 1), fit(data, 0)]
    print(rows, flush=True)
    for i in range(1, int(sys.argv[1]) + 1):
        rows.append(fit(data, 1, i))
        if i % 50 == 0:
            print(i, flush=True)
    write("shape1630.csv", rows)
    if len(rows) > 2:
        for k in list(rows[0])[2:]:
            print(
                k, rows[0][k], np.percentile([r[k] for r in rows[2:]], [2.5, 50, 97.5])
            )
