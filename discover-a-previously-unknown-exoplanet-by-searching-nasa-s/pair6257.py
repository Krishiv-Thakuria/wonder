"""Alternating luminous eclipses at the unresolved companion to TOI-6257.
Test a restricted physical family including eccentric major-axis views.
"""

from scipy.optimize import minimize

from model6257 import GM_sun, R_sun, fit, grid, np, occult, ratio, write
from pairbins import data, p


def pair(q, alpha, factor, light=1):
    # Approximate total band light and split it between the two stars.
    m1 = 0.22 * (light / (1 + q**alpha)) ** (1 / alpha)
    m2 = q * m1
    r1, r2 = factor * (np.array([m1, m2]) + 0.024) / 1.055
    a = (GM_sun.value * (m1 + m2) * (2 * p * 86400 / (2 * np.pi)) ** 2) ** (
        1 / 3
    ) / R_sun.value
    return m1, m2, r1, r2, a


def occulted(z, k):
    # The larger star can cover all of the smaller one.
    full = z <= k - 1
    m = ~full & (z < 1 + k)
    out = full.astype(float)
    if m.any():
        out[m] = occult(z[m], k, 0.4, 0.2)
    return out


def eclipse(a, r1, r2, ec, b, frac):
    # Eccentric anomaly from conjunction, observer on projected major axis.
    mean = 2 * np.pi * grid / (2 * p * 24)
    u = mean / (1 + ec)
    for _ in range(6):
        u -= (u + ec * np.sin(u) - mean) / (1 + ec * np.cos(u))
    z = (
        np.hypot(a * np.sqrt(1 - ec**2) * np.sin(u), b * (r1 + r2) * (np.cos(u) + ec))
        / r1
    )
    k = r2 / r1
    h = 2 * np.interp(1 + k, z, grid)
    return occulted(z, k) * frac * 1e6, h


def models(x, alpha, factor, light):
    q, b, ec = x[2:5]
    m1, m2, r1, r2, a = pair(q, alpha, factor, light)
    assert a * (1 - abs(ec)) > r1 + r2
    f = ratio * light / (1 + ratio * light) / (1 + q**alpha)
    primary, h1 = eclipse(a, r1, r2, ec, b, f)
    secondary, h2 = eclipse(a, r2, r1, -ec, b, f * q**alpha)
    return [primary, secondary], dict(
        m1=m1,
        m2=m2,
        r1=r1,
        r2=r2,
        a_rsun=a,
        h1=h1,
        h2=h2,
        d1=primary[0],
        d2=secondary[0],
    )


def integrate(profile, h):
    kernel = np.r_[0.5, np.ones(h - 1), 0.5] / h
    return np.convolve(np.r_[profile[:0:-1], profile], kernel, mode="same")[
        len(grid) - 1 :
    ]


def optimizer(sample, alpha, factor, light, parity, slack=False):
    t, y, s, n, w, project, minutes = sample
    odd = (n + parity) % 2
    masks = [
        (i, int(h), np.where((odd == i) & (minutes == h))[0])
        for i in range(2)
        for h in np.unique(minutes)
    ]

    def objective(x, extra=False):
        profiles, notes = models(x, alpha, factor, light)
        dx = np.abs(
            t - x[0] - x[1] * (n - 80) / 80 - (x[5] * (odd - 0.5) if slack else 0)
        )
        loss = np.zeros(len(t))
        for i, h, j in masks:
            loss[j] = np.interp(dx[j], grid, integrate(profiles[i], h), right=0)
        model = project(loss)
        gain = -w * model * (2 * y + model)
        if extra:
            return notes, gain, loss
        return -gain.sum()

    return objective


def solve(col, alpha, factor, light, parity, slack=False, obs=None):
    if obs is None:
        obs = data(col)
    objective = optimizer(obs, alpha, factor, light, parity, slack)
    bounds = [(-1.8, 1.8), (-1.8, 1.8), (0.42, 1.0), (0, 0.98), (-0.86, 0.86)]
    if slack:
        bounds.append((-1.8, 1.8))
    starts = [
        [q, b, ec] for q, b in [(0.97, 0.45), (0.62, 0.23)] for ec in [-0.58, 0, 0.58]
    ]
    results = []
    for s in starts:
        x = np.array([-0.3, 0.35, *s] + ([0.0] if slack else []))
        simplex = np.tile(x, (len(x) + 1, 1))
        steps = [0.33, 0.31, -0.08, 0.1, 0.1, 0.28]
        for j in range(len(x)):
            simplex[j + 1, j] += steps[j]
        results.append(
            minimize(
                objective,
                x,
                bounds=bounds,
                method="Nelder-Mead",
                options=dict(
                    initial_simplex=simplex, maxiter=830, xatol=0.0002, fatol=0.00002
                ),
            )
        )
    best = min(results, key=lambda u: u.fun)
    x = best.x
    notes, gain, loss = objective(x, True)
    out = dict(
        col=col,
        alpha=alpha,
        factor=factor,
        light=light,
        parity=parity,
        slack=int(slack),
        score=-best.fun,
        converged=int(best.success),
        next_score=-sorted(u.fun for u in results)[1],
        t0=x[0],
        drift=x[1],
        q=x[2],
        b=x[3],
        ecc_signed=x[4],
        delay=x[5] if slack else 0.0,
        **notes,
    )
    print(
        col,
        alpha,
        factor,
        light,
        parity,
        int(slack),
        round(-best.fun, 3),
        np.round(x, 3),
        np.round([notes[k] for k in ("h1", "h2", "d1", "d2")], 2),
        flush=True,
    )
    return out


def check():
    for c, ref in enumerate([30.25572231, 27.92208626]):
        assert abs(fit(data(c), "target", 0, c, "combined")["score"] - ref) < 0.0001
    z = np.array([0.0, 0.5, 2.0, 4.0])
    np.testing.assert_allclose(occulted(z, 2.0)[[0, 1, 3]], [1, 1, 0])
    for alpha in (2.5, 4.0, 6.0):
        for q in [0.42, 0.7, 1.0]:
            m, n, r, s, a = pair(q, alpha, 1.0)
            for ec in [-0.86, 0.0, 0.86]:
                _, h = eclipse(a, r, s, ec, 0.0, 1.0)
                beta = np.arcsin((r + s) / (a * np.sqrt(1 - ec * ec)))
                ref = 2 * p * 24 / np.pi * (beta + ec * np.sin(beta))
                assert abs(h - ref) < 0.001
    print("Reproduced primary fits and exact central contact durations", flush=True)


def run():
    check()
    cases = [
        (4.0, 1.0, 1.0, False),
        (4.0, 1.0, 1.0, True),
        (2.5, 1.0, 1.0, True),
        (6.0, 1.0, 1.0, True),
        (4.0, 1.25, 1.0, True),
        (4.0, 1.5, 1.0, True),
        (4.0, 2.0, 1.0, True),
        (4.0, 1.0, 0.7, True),
        (4.0, 1.0, 1.3, True),
    ]
    rows = []
    for a, f, l, b in cases:
        for col in (0, 1):
            for parity in (0, 1):
                rows.append(solve(col, a, f, l, parity, b))
        write("pair6257.csv", rows)


if __name__ == "__main__":
    run()
