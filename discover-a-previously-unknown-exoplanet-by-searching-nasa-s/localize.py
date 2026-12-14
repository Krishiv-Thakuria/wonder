"""Test whether the short-period flux deficit is centered on the host."""

import glob
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from follow import shape, write
from scipy.ndimage import shift
from scipy.optimize import least_squares
import warnings
from astropy.wcs import FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)
P = 9.99502526849
T = 4187.93656


def read(f):
    with fits.open(f) as h:
        a = h[1].data
        good = (a["QUALITY"] == 0) & np.isfinite(
            a["TIME"] + a["POS_CORR1"] + a["POS_CORR2"]
        )
        a = a[good]
        return (
            h[0].header["SECTOR"],
            WCS(h[2].header),
            a["TIME"],
            a["FLUX"].astype(float),
            a["POS_CORR1"].astype(float),
            a["POS_CORR2"].astype(float),
        )


def locate(f, point=True):
    s, w, t, cube, c1, c2 = read(f)
    x0, y0 = w.wcs.crpix - 1
    y, x = np.indices(cube.shape[1:])
    distance = np.hypot(x - x0, y - y0)
    sky = distance > 5
    use = distance < 2.8
    out = []
    for n in sorted(set(np.rint((t - T) / P).astype(int))):
        if n == 10:
            continue  # 28.896 day event overlaps
        dt = t - (T + P * n)
        m = abs(dt) < 0.44
        if (
            min(
                np.sum(m & (dt < -0.14)),
                np.sum(m & (dt > 0.14)),
                np.sum(abs(dt) < 0.07),
            )
            < 18
        ):
            continue
        v = cube[m].copy()
        v -= np.nanmedian(v[:, sky], axis=1)[:, None, None]
        at = np.nanmedian(v, axis=0)
        u = dt[m]
        cols = [np.ones_like(u), u, u * u]
        if point:
            cols.extend([c1[m], c2[m]])
        z = shape(u, 0.22768, 0.12057)
        A = np.column_stack(cols + [-z])
        b = v[:, use]
        ok = np.isfinite(b).all(axis=1)
        for _ in range(3):
            coef = np.linalg.lstsq(A[ok], b[ok], rcond=None)[0]
            resid = b - A @ coef
            scale = 1.4826 * np.nanmedian(abs(resid[ok]), axis=0)
            ok &= np.max(abs(resid) / scale, axis=1) < 6
        deficit = coef[-1]
        sigma = scale * np.sqrt(np.linalg.inv(A[ok].T @ A[ok])[-1, -1])
        template = np.nan_to_num(at)

        def fun(p):
            dx, dy, ppm, bg = p
            return (
                ppm * 1e-6 * shift(template, [dy, dx], order=3)[use] + bg - deficit
            ) / sigma

        fit = least_squares(
            fun, [0, 0, 300, 0], bounds=([-1.9, -1.9, 0, -100], [1.9, 1.9, 2000, 100])
        )
        dx, dy, ppm, bg = fit.x
        X = w.pixel_scale_matrix * 3600
        east, north = X @ np.array([dx, dy])
        d2 = deficit @ deficit
        row = dict(
            sector=s,
            cycle=int(n),
            east=east,
            north=north,
            ppm=ppm,
            chi2=fit.fun @ fit.fun,
        )
        for rad in [1.5, 2, 2.7]:
            ap = distance[use] < rad
            row["r" + str(rad)] = 1e6 * deficit[ap].sum() / at[use][ap].sum()
        out.append(row)
    return out


if __name__ == "__main__":
    for point in [True, False]:
        rs = sum(
            [
                locate(f, point)
                for f in sorted(glob.glob("*-0000000146282666-*_tp.fits"))
            ],
            [],
        )
        write(f"pixel{int(point)}.csv", rs)
        for k in ["east", "north", "ppm", "r1.5", "r2", "r2.7"]:
            v = np.array([r[k] for r in rs])
            print(
                point, k, round(v.mean(), 2), round(v.std(ddof=1) / np.sqrt(len(v)), 2)
            )
