"""Linearized location of each dimming from spatial derivatives of the response."""

from contrast import measure, glob, np, short, long

for order in (2, 1, 0):
    pairs = []
    for f in sorted(glob.glob("*146282666*tp.fits")):
        for a, b in zip(measure(f, order, 1), measure(f, order, 2), strict=True):
            assert a[:3] == b[:3]
            pairs.append(
                (a[0], a[1], np.array([a[3], b[3]]), np.column_stack([a[4], b[4]]))
            )
    for p, depth in [(short[1], 266), (long[1], 450)]:
        rng = np.random.default_rng(529)
        W = np.zeros((2, 2))
        sim = np.zeros((20000, 2))
        obs = np.zeros(2)
        parts = []
        for period, s, z, ctrl in pairs:
            if period != p:
                continue
            w = np.linalg.inv(np.cov(ctrl.T))
            parts.append((s, w, w @ z))
            W += w
            sim += rng.choice(ctrl, 20000) @ w
            obs += w @ z
        result = obs @ np.linalg.inv(W) / depth
        trials = sim @ np.linalg.inv(W) / depth
        inv = np.linalg.inv(np.cov(trials.T))

        def test(dx):
            return np.mean(np.sum(trials * (trials @ inv), 1) >= dx @ inv @ dx)

        print(
            order,
            round(p, 3),
            result.round(2),
            trials.std(0).round(2),
            test(result),
            flush=True,
        )

        if order == 2:
            for k in sorted(set(x[0] for x in parts)):
                left = [r for r in parts if r[0] != k]
                print(
                    "omit",
                    k,
                    (
                        np.linalg.solve(
                            sum(r[1] for r in left), sum(r[2] for r in left)
                        )
                        / depth
                    ).round(2),
                    flush=True,
                )
