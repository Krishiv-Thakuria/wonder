"""Two alternatives for the 39 TOI-6257 windows, including exposure averaging.
The scores depend on empirical weighting. Neither is a calibrated likelihood.
"""

from fit6257 import segments, np, p, e, write
from astropy.constants import R_sun, R_earth, GM_sun, au
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
import sys

nodes, weights = leggauss(24)
grid = np.arange(0, 541) / 60
ratio = 10 ** (-0.4 * (18.1205 - 10.6713))


def occult(z, k, u, v):
    """Fraction of quadratic-limb-darkened starlight blocked at projected distance z."""
    ans = np.zeros_like(z)
    ok = z < 1 + k
    d = z[ok, None]
    lo = np.abs(k - d)
    hi = np.minimum(1.0, k + d)
    # No partially covered annuli when a larger disk completely covers the source.
    lo = np.minimum(lo, hi)
    r = (hi + lo + (hi - lo) * nodes) / 2
    cos = (r * r + d * d - k * k) / (2 * np.maximum(1.0e-18, r * d))
    mu = np.sqrt(np.maximum(0, 1 - r * r))
    intensity = 1 - u * (1 - mu) - v * (1 - mu) ** 2
    rings = (
        (hi - lo)[:, 0]
        * np.sum(weights * r * intensity * np.arccos(np.clip(cos, -1, 1)), axis=1)
        / np.pi
    )
    full = np.clip(k - d[:, 0], 0, 1) ** 2
    inside = (
        (1 - u - v) * full
        + (u + 2 * v) * 2 / 3 * (1 - (1 - full) ** 1.5)
        - v * (full - 0.5 * full * full)
    )
    ans[ok] = (rings + inside) / (1 - u / 3 - v / 6)
    return ans


def binned(samples, col):
    chunks = []
    for sec, n, x, Q, a, dt, sigma in samples:
        folds = max(1, round((1 / 6) / dt))
        step = dt * folds
        i = np.rint((x - x[0]) / step).astype(int)
        total = np.bincount(i)
        good = total >= max(0.5 * folds, 1)

        def avg(v):
            return np.bincount(i, weights=v)[good] / total[good]

        t = avg(x)
        q = np.linalg.qr(np.column_stack([np.ones(len(t)), t]))[0]
        chunks.append(
            np.column_stack(
                [
                    t,
                    avg(a[:, col]),
                    q,
                    *[
                        np.full(len(t), x)
                        for x in (sec, n, sigma[col], round(step * 60))
                    ],
                ]
            )
        )
    a = np.vstack(chunks)
    t, y, q0, q1, sec, n, sigma, minutes = a.T
    _, idx = np.unique(n, return_inverse=True)
    assert len(set(n)) == len(samples)

    def project(z):
        return z - sum(q * np.bincount(idx, weights=z * q)[idx] for q in [q0, q1])

    ncore = np.bincount(idx, weights=(abs(t) < 2.52).astype(float))
    w = 1 / (sigma**2 * ncore[idx])
    return t, project(y), sec, n, w, project, minutes


def fit(b, mode, rep, col, group, orbit=None):
    t, y, sec, n, w, project, minutes = b
    rng = np.random.default_rng(625722 + rep)
    mass, R, T = 1.262, 1.31864, 6353.0
    u, v = 0.32, 0.22
    if rep:
        ids, j = np.unique(sec, return_inverse=True)
        mult = np.bincount(rng.integers(len(ids), size=len(ids)), minlength=len(ids))
        w = w * mult[j]
        mass, R, T = rng.normal([mass, R, T], [0.197608, 0.0586433, 131.855])
        u, v = rng.normal([u, v], 0.06)
    ar = (GM_sun.value * mass * (p * 86400 / (2 * np.pi)) ** 2) ** (1 / 3) / (
        R * R_sun.value
    )
    segments_by_width = [
        (np.where(minutes == h)[0], int(h)) for h in np.unique(minutes)
    ]
    if mode == "target":
        bounds = [(-1.8, 1.8), (-1.8, 1.8), (0, 0.95), (0.3, 3.0)]
        x0 = [-0.5, 0.25, 0.12, 1.4]
    else:
        bounds = [(-1.8, 1.8), (-1.8, 1.8), (0, 0.98), (0.20, 0.999), (2.0, 8.0)]
        x0 = [-0.5, 0.25, 0.10, 0.44, 5.6]

    if orbit is not None:
        assert mode == "neighbor"
        x0 = x0[:4]
        bounds = bounds[:4]

    def shape(q):
        if mode == "target":
            k = q[3] * 0.01
            impact = np.sqrt(q[2])
            z = np.sqrt(
                impact**2
                + (ar**2 - impact**2) * np.sin(2 * np.pi * grid / (p * 24)) ** 2
            )
            h = (
                p
                * 24
                / np.pi
                * np.arcsin(np.sqrt(((1 + k) ** 2 - impact**2) / (ar**2 - impact**2)))
            )
            depth = occult(z, k, u, v) * 1.0e6 / (1 + ratio)
        else:
            k = q[3]
            impact = np.sqrt(q[2]) * (1 + k)
            if orbit is not None:
                z = orbit(impact)
                h = 2 * np.interp(1 + k, z, grid)
            else:
                h = q[4]
                z = np.sqrt(
                    impact**2 + ((1 + k) ** 2 - impact**2) * (2 * grid / h) ** 2
                )
            depth = occult(z, k, 0.4, 0.2) * 1.0e6 * ratio / (1 + ratio)
        return depth, k, impact, h

    def objective(q):
        depth = shape(q)[0]
        dx = np.abs(t - q[0] - q[1] * (n - 80) / 80)
        loss = np.empty_like(t)
        for idx, h in segments_by_width:
            window = np.r_[0.5, np.ones(h - 1), 0.5] / h
            v = np.convolve(np.r_[depth[:0:-1], depth], window, mode="same")[
                len(grid) - 1 :
            ]
            loss[idx] = np.interp(dx[idx], grid, v, right=0)
        m = project(loss)
        return np.sum(w * m * (2 * y + m))

    # Several starting geometries limit numerical sensitivity near zero impact.
    def opt(b2):
        q = x0.copy()
        q[2] = b2
        simple = np.tile(q, (len(q) + 1, 1)).astype(float)
        for j in range(len(q)):
            simple[j + 1, j] += [
                0.3,
                0.3,
                0.18,
                0.2 if mode == "target" else 0.11,
                0.5,
            ][j]
        return minimize(
            objective,
            q,
            method="Nelder-Mead",
            bounds=bounds,
            options=dict(
                maxiter=700, xatol=0.0003, fatol=0.00003, initial_simplex=simple
            ),
        )

    result = min(
        [opt(j) for j in ([0.12, 0.55] if not rep else [0.12])], key=lambda x: x.fun
    )
    q = result.x
    depth, k, b0, h = shape(q)
    return dict(
        group=group,
        col=col,
        mode=mode,
        rep=rep,
        converged=int(result.success),
        period=p + q[1] / (80 * 24),
        btjd80=e + 80 * p + q[0] / 24,
        duration=h,
        peak=depth[0],
        impact=b0,
        k=k,
        score=-result.fun,
        radius_earth=k * R * R_sun.value / R_earth.value if mode == "target" else "",
        a_au=ar * R * R_sun.value / au.value if mode == "target" else "",
        teq_zero=T / np.sqrt(2 * ar) if mode == "target" else "",
    )


if __name__ == "__main__":
    z = np.arange(0, 2.05, 0.01)
    for k in [0.014, 0.4, 0.9]:
        f = occult(z, k, 0, 0)
        assert abs(f[0] - k * k) < 1e-6 and max(np.diff(f)) < 0.00001 and f[-1] == 0
    a, b = [segments(g) for g in ["spoc", "qlp"]]
    rows = []
    for col in [0, 1]:
        for group, sample in [("combined", a + b), ("spoc", a), ("qlp", b)]:
            data = binned(sample, col)
            for mode in ["target", "neighbor"]:
                row = fit(data, mode, 0, col, group)
                rows.append(row)
                print(
                    group,
                    col,
                    mode,
                    *[
                        round(row[k], 5)
                        for k in [
                            "period",
                            "btjd80",
                            "duration",
                            "peak",
                            "impact",
                            "k",
                            "score",
                        ]
                    ],
                    flush=True,
                )
    write("model6257.csv", rows)
    data = binned(a + b, 0)
    for rep in range(1, int(sys.argv[1]) + 1):
        rows.append(fit(data, "target", rep, 0, "combined"))
        if rep % 25 == 0:
            print(rep, flush=True)
            write("model6257.csv", rows)
    write("model6257.csv", rows)
    for k in [
        "period",
        "btjd80",
        "duration",
        "peak",
        "impact",
        "radius_earth",
        "a_au",
        "teq_zero",
    ]:
        v = [r[k] for r in rows if r["rep"]]
        if v:
            print(k, np.percentile(v, [2.5, 50, 97.5]))
