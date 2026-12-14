"""Independent aperture search with published b/c masks and no period-ratio prior."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import BSpline
from tpf1438 import names
from measure import write
from pathlib import Path
import io, subprocess, sys


def mad(y):
    return 1.4826 * np.median(abs(y - np.median(y)))


def extract(f):
    h = fits.open(f)
    a = h[1].data
    x, y = WCS(h[2].header).all_world2pix(280.923772, 74.93784, 0)
    j, i = np.indices(h[2].data.shape)
    mask = np.hypot(i - x, j - y) < 2.05
    t = a["TIME"]
    star = a["FLUX"][:, mask].astype(float).sum(1)
    sky = a["FLUX_BKG"][:, mask].astype(float).mean(1)
    u, v = a["POS_CORR1"], a["POS_CORR2"]
    ok = (a["QUALITY"] == 0) & np.isfinite(t + star + sky + u + v)
    for p, e, d in [(5.139670, 1683.6256, 1.04 / 24), (9.428089, 1689.9136, 1.67 / 24)]:
        ok &= abs((t - e + p / 2) % p - p / 2) > max(0.08, 1.8 * d)
    data = np.column_stack([t, star, sky, u, v])[ok]
    h.close()
    return detrend(data)


def detrend(data):
    blocks = []
    for z in np.split(data, np.where(np.diff(data[:, 0]) > 0.35)[0] + 1):
        if len(z) < 400:
            continue
        t, y, b, u, v = z.T
        y = 1e6 * (y / np.median(y) - 1)
        knots = np.r_[
            np.repeat(t.min(), 3),
            np.linspace(t.min(), t.max(), int(np.ceil(np.ptp(t) / 0.65)) + 1),
            np.repeat(t.max(), 3),
        ]
        X = np.column_stack(
            [BSpline.design_matrix(t, knots, 3).toarray(), b, u, v, u * v, u * u, v * v]
        )
        keep = abs(y - np.median(y)) < 8 * mad(y)
        for _ in range(4):
            m = np.linalg.lstsq(X[keep], y[keep], rcond=None)[0]
            resid = y - X @ m
            keep &= abs(resid) < 4.5 * mad(resid[keep])
        g = np.floor((t[keep] - t.min()) * 144).astype(int)
        n = np.bincount(g)
        good = n >= 3

        def avg(x):
            return np.bincount(g, weights=x[keep])[good] / n[good]

        binned = avg(resid)
        blocks.append(
            np.column_stack([avg(t), binned, np.full(len(binned), mad(binned))])
        )
    return np.vstack(blocks)


def search(data, tag, exe="direct1438"):
    b = io.StringIO()
    np.savetxt(b, data, fmt="%.12g")
    r = np.loadtxt(
        io.BytesIO(subprocess.check_output(["./" + exe], input=b.getvalue().encode()))
    )
    rows = []
    for sign, j in [(1, 1), (-1, 4)]:
        peaks = []
        for i in np.argsort(-r[:, j]):
            p = r[i, 0]
            if any(abs(p / q - 1) < 0.001 for q in peaks):
                continue
            peaks.append(p)
            sc, e, w = r[i, j : j + 3]
            rows.append(dict(sign=sign, period=p, score=sc, epoch=e, width=w))
            if len(peaks) <= 4:
                print(tag, sign, p, sc, e, w, flush=True)
            if len(peaks) >= 30:
                break
    write(exe + "_" + tag + ".csv", rows)


if __name__ == "__main__":
    rows = []
    for name in sorted(names()):
        cache = Path("ap" + name.split("-")[1] + ".npy")
        if not cache.exists():
            np.save(cache, extract(name))
        z = np.load(cache)
        rows.append(np.column_stack([z, np.full(len(z), int(name.split("-")[1][1:]))]))
    a = np.vstack(rows)
    print(len(a), flush=True)
    search(a[:, :3], "all")
    if "--eras" in sys.argv:
        for i, m in enumerate(
            [a[:, 3] < 27, (a[:, 3] >= 27) & (a[:, 3] < 70), a[:, 3] >= 70]
        ):
            search(a[~m, :3], f"omit{i}")
