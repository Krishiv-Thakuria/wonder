"""Retrospective blind, double-sided TESS BLS on TIC 146282666 across all sectors."""

from cleanfit import mask, load
from astropy.timeseries import BoxLeastSquares
import numpy as np, time, sys
from scipy.ndimage import median_filter


def inputs(a, col=2):
    data = []
    for sector in np.unique(a[:, 1]):
        t, y = a[a[:, 1] == sector][:, [0, col]].T
        valid = mask(t)
        t, y = t[valid], y[valid]
        idx = np.floor((t - t[0]) * 72).astype(int)
        n = np.bincount(idx)
        ok = n >= 6
        t, y = [np.bincount(idx, weights=z)[ok] / n[ok] for z in [t, y]]
        z = y - median_filter(y, 109, mode="reflect")
        sig = 1.4826 * np.median(abs(z - np.median(z)))
        good = abs(z) < 5 * sig
        data.append(
            np.column_stack([t[good], z[good], z[good] * 0 + sig, z[good] * 0 + sector])
        )
    return np.vstack(data)


def scan(a, sign, shortest=0.72, longest=18, step=0.022):
    start = time.time()
    t, y, dy, s = a.T
    grid = 1 / np.arange(1 / longest, 1 / shortest, step / np.ptp(t))
    model = BoxLeastSquares(t, sign * y, dy)
    best = model.power(
        grid, [0.066, 0.1, 0.133, 0.166, 0.20, 0.233], oversample=4, objective="snr"
    )
    used = np.array([])
    for i in np.argsort(-best.power):
        p = best.period[i]
        if np.any(abs(used - p) < 0.002 * p):
            continue
        print(
            sign,
            *np.round(
                [
                    p,
                    best.transit_time[i],
                    best.power[i],
                    best.depth[i],
                    best.duration[i],
                ],
                6,
            ),
            flush=True,
        )
        used = np.append(used, p)
        if len(used) >= 10:
            break
    print(len(grid), time.time() - start, flush=True)


if __name__ == "__main__":
    a = inputs(load("146282666"))
    for sign in [1, -1]:
        scan(a, sign)
