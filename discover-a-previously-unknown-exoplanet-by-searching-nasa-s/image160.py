"""Joint difference-image fit in sky coordinates for the TIC 160191930 windows."""

from localize import read, glob, np, least_squares, shift, shape, write
from test160 import P, E, D


def frames(f, point=True):
    s, w, t, cube, u, v = read(f)
    x0, y0 = w.wcs.crpix - 1
    y, x = np.indices(cube.shape[1:])
    r = np.hypot(x - x0, y - y0)
    sky = r > 5
    keep = r < 3.1
    R = np.linalg.inv(w.pixel_scale_matrix * 3600)
    for n in np.unique(np.rint((t - E) / P)):
        z = (t - E - n * P) / D
        m = abs(z) < 2.3
        a = z[m]
        if min(sum(a < -0.85), sum(a > 0.85), sum(abs(a) < 0.35)) < 0.32 * D * 720:
            continue
        frames = cube[m].copy()
        frames -= np.nanmedian(frames[:, sky], axis=1)[:, None, None]
        image = np.nan_to_num(np.nanmedian(frames, axis=0))
        Y = frames[:, keep]
        X = np.column_stack(
            [1 + 0 * a, a] + ([u[m], v[m]] if point else []) + [-shape(a, 1.0, 0.17)]
        )
        ok = np.isfinite(Y).all(1)
        for i in range(3):
            B = np.linalg.lstsq(X[ok], Y[ok], rcond=None)[0]
            res = Y - X @ B
            scale = 1.4826 * np.median(abs(res[ok]), axis=0)
            ok &= np.max(abs(res) / np.maximum(scale, 1e-6), axis=1) < 6
        err = scale * np.sqrt(np.linalg.inv(X[ok].T @ X[ok])[-1, -1])
        yield s, int(n), image, keep, R, B[-1], err, r[keep]


def fit(data):
    def fun(theta):
        east, north, depth = theta
        out = []
        for s, n, image, keep, R, y, err, r in data:
            dx, dy = R @ [east, north]
            diff = y - 1e-6 * depth * shift(image, [dy, dx], order=3)[keep]
            out.extend((diff - np.average(diff, weights=err**-2)) / err)
        return np.array(out)

    sol = least_squares(
        fun, [0, 0, 160], bounds=([-35, -35, 0], [35, 35, 2000]), x_scale="jac"
    )
    centered = least_squares(lambda x: fun([0, 0, x[0]]), [160], bounds=(0, 2000))
    return np.r_[sol.x, 2 * (centered.cost - sol.cost), centered.x]


def run(point):
    data = [
        r for f in sorted(glob.glob("*0160191930-*_tp.fits")) for r in frames(f, point)
    ]
    print("pointing", point, len(data), "east north ppm chi2_gain centered_ppm")
    sectors = sorted(set(q[0] for q in data))
    print("all", fit(data).round(2))
    for s in sectors:
        print(
            "only",
            s,
            fit([q for q in data if q[0] == s]).round(2),
            "omit",
            fit([q for q in data if q[0] != s]).round(2),
        )
    rows = []
    for s, n, image, keep, R, y, err, r in data:
        row = dict(sector=s, n=n)
        for rad in (1.5, 2, 2.7):
            m = r < rad
            row[str(rad)] = 1e6 * y[m].sum() / image[keep][m].sum()
        rows.append(row)
    write("img160_" + str(int(point)) + ".csv", rows)
    for key in ["1.5", "2", "2.7"]:
        v = np.array([q[key] for q in rows])
        print(
            key,
            sum(v > 0),
            round(v.mean(), 2),
            round(v.std(ddof=1) / np.sqrt(len(v)), 2),
        )


if __name__ == "__main__":
    for b in [True, False]:
        run(b)
