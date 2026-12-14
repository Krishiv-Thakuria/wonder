"""Measure only the fraction of lost light with the spatial pattern of the neighbor."""

from blend import sector, short, long, shape, np, glob


def measure(f, order, axis=0):
    s, t, b, u, v, templates = sector(f, contrast="gradient" if axis else True)
    # A linear combination of pixels with zero response to target and sky,
    # unit response to the modeled neighboring star, in ppm of total light.
    mat = np.column_stack([*templates, np.ones(b.shape[1])])
    if axis == 2:
        mat[:, [1, 2]] = mat[:, [2, 1]]
    noise = np.sqrt(np.maximum(100, templates[0] * 1e6))
    w = np.linalg.pinv(mat / noise[:, None])[1] / noise
    assert np.allclose(w @ mat, np.eye(mat.shape[1])[1], atol=1e-7)
    z = b @ w
    ok = np.isfinite(z)
    for e, p, d in (short, long):
        ok &= abs((t - e + p / 2) % p - p / 2) > 0.32
    # Fit position changes only on out-of-event data. Split at larger gaps.
    for ir in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.35)[0] + 1):
        if ok[ir].sum() < 90:
            z[ir] = np.nan
            continue
        a, c = u[ir], v[ir]
        X = np.column_stack(
            [a * 0 + 1]
            + ([a, c] if order else [])
            + ([a * a, a * c, c * c] if order == 2 else [])
        )
        keep = ok[ir]
        for _ in range(3):
            y = z[ir] - X @ np.linalg.lstsq(X[keep], z[ir][keep], rcond=None)[0]
            keep &= abs(y) < 6 * 1.4826 * np.median(abs(y[keep]))
        z[ir] = y

    def estimate(mid, d):
        dt = t - mid
        ix = (abs(dt) < 0.55) & np.isfinite(z)
        a = dt[ix]
        if min(sum(a < -0.19), sum(a > 0.19), sum(abs(a) < 0.075)) < 18:
            return
        X = np.column_stack([1 + 0 * a, a, a * a, -shape(a, d, 0.11)])
        y = z[ix]
        keep = np.ones(len(y), bool)
        for _ in range(3):
            coef = np.linalg.lstsq(X[keep], y[keep], rcond=None)[0]
            r = y - X @ coef
            keep &= abs(r) < 6 * 1.4826 * np.median(abs(r[keep]))
        return coef[-1]

    for ep, p, d in [short, long]:
        ctrl = np.arange(t.min() + 0.42, t.max() - 0.42, 0.10)
        for a, c, _ in [short, long]:
            ctrl = ctrl[abs((ctrl - a + c / 2) % c - c / 2) > 0.88]
        null = np.array([r for h in ctrl if (r := estimate(h, d)) is not None])
        for n in np.unique(np.rint((t - ep) / p)):
            if n == (10 if p < 15 else 100):
                continue
            r = estimate(ep + n * p, d)
            if r is not None:
                yield p, s, n, r, null


if __name__ == "__main__":
    rng = np.random.default_rng(53620)
    for order in (0, 1, 2):
        rows = [
            r
            for f in sorted(glob.glob("*146282666*tp.fits"))
            for r in measure(f, order)
        ]
        for period, depth in [(short[1], 266), (long[1], 450)]:
            subset = [r for r in rows if r[0] == period]
            _, s, n, z, controls = zip(*subset)
            w = np.array([1 / np.var(v) for v in controls])
            obs = np.average(z, weights=w)
            sim = np.average(
                [rng.choice(v, 20000) for v in controls], axis=0, weights=w
            )
            drop = [np.average(z, weights=w * (np.array(s) != k)) for k in set(s)]
            print(
                "order,period,count,ppm,control SD,5/95%,omit sector range,neighbor lower tail",
                order,
                period,
                len(z),
                round(obs, 1),
                round(sim.std(), 1),
                np.percentile(sim, [5, 95]).round(1),
                np.round([min(drop), max(drop)], 1),
                np.mean(sim + depth <= obs),
            )
            print(
                "sector,cycle,ppm,control SD",
                [
                    (int(a), int(b), round(c), round(v.std()))
                    for a, b, c, v in zip(s, n, z, controls)
                ],
            )
