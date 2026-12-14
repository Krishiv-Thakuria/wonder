"""Profiled difference-image fits at two sky positions with empirical noise controls."""

from localize import read, shape, glob, np, least_squares
from responses import responses
from scipy.ndimage import map_coordinates, spline_filter

short = (4187.93096, 9.99498949, 0.23076)
long = (1398.33255, 28.896302, 0.295)


def sector(f, target=short, point=True, contrast=False):
    s, w, t, cube, u, v = read(f)
    y, x = np.indices(cube.shape[1:])
    cx, cy = w.wcs.crpix - 1
    r = np.hypot(x - cx, y - cy)
    sel = r < 2.7
    y, x = y[sel], x[sel]
    b = cube[:, sel] - np.nanmedian(cube[:, r > 5], axis=1)[:, None]
    ref = np.nanmedian(b, axis=0)
    grid = spline_filter(responses(f))

    def prf(ax, ay):
        return map_coordinates(
            grid, [58 + 9 * (y - ay), 58 + 9 * (x - ax)], prefilter=False
        )

    res = least_squares(
        lambda z: (z[2] * prf(*z[:2]) + z[3] - ref) / np.sqrt(np.maximum(100, ref)),
        [cx, cy, ref.sum(), 0],
    )
    ax, ay, flux, _ = res.x

    def profile(e, n):
        dx, dy = np.linalg.solve(w.pixel_scale_matrix * 3600, [e, n])
        return (ref + flux * (prf(ax + dx, ay + dy) - prf(ax, ay))) * 1e-6

    nb = (35.98641205914, -34.10913237214)
    off = (np.array(nb) - w.wcs.crval) * 3600 * [np.cos(np.deg2rad(nb[1])), 1]
    templates = np.array([profile(0, 0), profile(*off)])
    if contrast == "gradient":
        gradients = [(profile(*delta) - profile(*(-delta))) / 2 for delta in np.eye(2)]
        return s, t, b, u, v, np.array([templates[0], *gradients])
    if contrast:
        return s, t, b, u, v, templates
    ep, p, d = target

    def image(mid):
        dt = t - mid
        i = (abs(dt) < 0.55) & np.isfinite(b).all(axis=1)
        a = dt[i]
        if min(sum(a < -0.19), sum(a > 0.19), sum(abs(a) < 0.075)) < 18:
            return
        mat = np.column_stack(
            [a * 0 + 1, a, a * a]
            + ([u[i], v[i]] if point else [])
            + ([u[i] ** 2, v[i] ** 2, u[i] * v[i]] if point == "quadratic" else [])
            + [-shape(a, d, 0.11)]
        )
        z = b[i]
        ok = np.ones(len(a), bool)
        for _ in range(3):
            coef = np.linalg.lstsq(mat[ok], z[ok], rcond=None)[0]
            resid = z - mat @ coef
            ok &= (
                np.max(
                    abs(resid)
                    / np.maximum(0.01, 1.4826 * np.median(abs(resid[ok]), axis=0)),
                    axis=1,
                )
                < 6
            )
        return coef[-1]

    trials = np.arange(t.min() + 0.4, t.max() - 0.4, 0.22)
    for e, per, _ in [short, long]:
        trials = trials[abs((trials - e + per / 2) % per - per / 2) > 0.78]
    controls = np.array([a for h in trials if (a := image(h)) is not None])
    cov = np.cov(controls.T)
    prec = np.linalg.inv(0.8 * cov + 0.2 * np.diag(cov.diagonal()))
    col = prec.sum(0)
    prec -= np.outer(col, col) / col.sum()
    obs = []
    for n in np.unique(np.rint((t - ep) / p)):
        if n == (10 if target == short else 100):
            continue
        z = image(ep + n * p)
        if z is not None:
            obs.append(z)
    if not obs:
        return
    q = templates @ prec
    return (
        s,
        len(obs),
        q @ np.sum(obs, axis=0),
        len(obs) * q @ templates.T,
        controls @ q.T,
    )


def evaluate(records, depth):
    def scores(b, a):
        return np.maximum(0, b) ** 2 / a, b / a

    rng = np.random.default_rng(755)
    b = sum(r[2] for r in records)
    A = sum(r[3] for r in records)
    a = A.diagonal()
    power, amp = scores(b, a)
    print("sectors,counts", [(r[0], r[1]) for r in records])
    print("target vs neighbor score, fitted ppm", power.round(2), amp.round(1))

    def delta(z):
        h = scores(z, a)[0]
        return h[..., 0] - h[..., 1]

    print(
        "observed score difference",
        round(delta(b), 2),
        "omit one sector",
        [
            round(
                float((np.array([1, -1]) @ scores(b - r[2], a - r[3].diagonal())[0])), 2
            )
            for r in records
        ],
    )
    noise = sum(
        (c - c.mean(0))[rng.integers(0, len(c), (10000, n))].sum(1)
        for _, n, _, _, c in records
    )
    for i in range(2):
        sim = delta(noise + depth * A[:, i])
        print(
            "inject",
            i,
            "quantiles",
            np.percentile(sim, [5, 50, 95]).round(2),
            "fraction at or above observed",
            np.mean(sim >= delta(b)),
        )


if __name__ == "__main__":
    for target in [short, long]:
        for point in ["quadratic", True, False]:
            print(target, point, flush=True)
            evaluate(
                [
                    r
                    for f in sorted(glob.glob("*146282666*tp.fits"))
                    if (r := sector(f, target, point))
                ],
                266 if target == short else 450,
            )
