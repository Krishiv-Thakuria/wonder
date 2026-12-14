"""Recover the displaced source in TESS images with an empirical PSF."""

from localize import read, shape, np, least_squares
from scipy.ndimage import shift
from companions import product
from pathlib import Path
import csv


def event_images(f):
    sector, w, t, cube, u, v = read(f)
    y, x = np.indices(cube.shape[1:])
    cx, cy = w.wcs.crpix - 1
    r = np.hypot(x - cx, y - cy)
    sky = np.nanmedian(cube[:, r > 5], axis=1)
    cube -= sky[:, None, None]
    ref = np.nanmedian(cube, axis=0)
    m = r < 3.4
    pix = cube[:, m]
    e, p, d = 4076.58627522013, 2.1747242805338263, 0.0825

    def delta(c):
        dt = (t - c) / d
        ii = (abs(dt) < 2.75) & np.isfinite(pix).all(1)
        a = dt[ii]
        if min(sum(a < -0.85), sum(a > 0.85), sum(abs(a) < 0.32)) < 18:
            return
        X = np.column_stack(
            (np.ones(len(a)), a, a * a, u[ii], v[ii], -shape(a, d, 0.18))
        )
        z = pix[ii]
        good = np.ones(len(a), bool)
        for _ in range(3):
            coef = np.linalg.lstsq(X[good], z[good], rcond=None)[0]
            err = z - X @ coef
            good &= np.all(
                abs(err)
                < 7 * np.maximum(0.01, np.median(abs(err[good]), axis=0) * 1.4826),
                axis=1,
            )
        return coef[-1]

    def stack(c):
        return [
            z
            for n in np.unique(np.rint((t - c) / p))
            if (z := delta(c + n * p)) is not None
        ]

    obs = stack(e)
    ctrl = np.array(
        [z for phase in np.arange(0.5, p - 0.49, 0.15) for z in stack(e + phase)]
    )
    A = w.pixel_scale_matrix * 3600

    def model(z):
        east, north, depth, sky = z
        dx, dy = np.linalg.solve(A, [east, north])
        return shift(ref, (dy, dx), order=3, mode="nearest")[m] * depth * 1e-6 + sky

    var = 0.85 * np.cov(ctrl.T) + 0.15 * np.diag(ctrl.var(axis=0))
    L = np.linalg.inv(np.linalg.cholesky(var))

    def locate(average):
        def loss(z):
            return L @ (average - model(z))

        sol = least_squares(
            loss,
            [0.0, 0.0, 150.0, 0.0],
            bounds=([-45, -45, 0, -np.inf], [45, 45, 2000, np.inf]),
            x_scale=[15, 15, 150, 1],
        )
        return sol.x[:3]

    avg = np.mean(obs, axis=0)
    fit = locate(avg)
    print(sector, len(obs), len(ctrl), "east,north,ppm", fit.round(2), flush=True)
    return fit


if __name__ == "__main__":
    files = [
        line.split()[0].replace("_lc", "_tp")
        for line in (Path(__file__).parent / "thirdproducts.txt")
        .read_text()
        .splitlines()
        if "294883738" in line
    ]
    hits = []
    for name in files:
        if not Path(name).exists():
            product(name)
        hits.append(event_images(name))
    a = np.array(hits)
    print("mean, SE", a.mean(0), a.std(0, ddof=1) / np.sqrt(len(a)))
