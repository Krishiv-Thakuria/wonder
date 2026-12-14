"""Independent numerical check of the sparse fold and recovery of artificial transit times."""

from k2search import np, widths, tick, predict, scan, pointing, contrast


def validate():
    rng = np.random.default_rng(51276)
    blocks = []
    for c, offset, n in [(5, 72, 6531), (16, 91361, 6765), (18, 106827, 4131)]:
        z = rng.normal(0, 0.9, size=(len(widths), n))
        z[:, rng.uniform(size=n) < 0.19] = 0
        blocks.append(dict(start=offset, combo=z, c=c))
    periods = np.array(
        [
            83.1,
            97.0,
            156.23,
            237.13,
            511.532,
            655.3,
            781.2,
            975.3,
            1065.7,
            1441.6,
            2071.8,
        ]
    )
    g = np.column_stack((periods * tick, np.arange(len(periods)) % len(widths)))
    answers = scan(blocks, g)
    for k, (period, d) in enumerate(g):
        p = period / tick
        starts = np.floor(np.arange(1 + int(112000 / p)) * p + 0.5).astype(int)
        phases = np.arange(int(np.ceil(p)))
        total = []
        counts = []
        for b in blocks:
            index = starts[:, None] + phases[None, :] - b["start"]
            z = b["combo"][int(d)].astype("f4")
            v = np.where(
                (index >= 0) & (index < len(z)), z[index.clip(0, len(z) - 1)], 0
            )
            total.append(v.sum(0))
            counts.append((v != 0).sum(0))
        s = np.asarray(total, dtype=float)
        n = np.asarray(counts)
        m = n.sum(0)
        for sign, col in [(1, 0), (-1, 3)]:
            valid = (m >= 6) & (
                (((s * sign) >= 1.25 * np.sqrt(n)) & (n >= 2)).sum(0) >= 2
            )
            best = np.maximum(
                0, np.where(valid, sign * s.sum(0) / np.sqrt(np.maximum(1, m)), 0)
            )
            j = best.argmax()
            want = [best[j], j, m[j]] if best[j] > 0 else [0, 0, 0]
            np.testing.assert_allclose(answers[k, col : col + 3], want, atol=3e-5)
    t = np.arange(0.0, 10.0, 0.02043)
    y = t[:, None] * [800.0, -1200.0]
    y[abs(t - 5) < 0.05] -= [143.0, 318.0]
    got, valid = contrast(t, y, np.array([5.0]), 0.1)
    assert valid[0]
    np.testing.assert_allclose(got, [[143.0, 318.0]])
    print("11 disjoint folds, both signs and sloped baselines passed")


def injection():
    p, e, d = 7.6312384, 141.357, 0.115
    rng = np.random.default_rng(815574)
    data = {}
    for campaign, start, days in [
        (5, 140.0, 75.0),
        (16, 1098.0, 79.0),
        (18, 1255.0, 48.0),
    ]:
        t = np.arange(start, start + days, 0.020433)
        t = t[rng.random(len(t)) > 0.11]
        offset = (t - e + p / 2) % p - p / 2
        depth = 460 * np.clip((d / 2 - abs(offset)) / 0.018, 0, 1)
        stellar = (
            900.0 * np.sin(2 * np.pi * t / 14) + rng.normal(0, 160, len(t)) - depth
        )
        drift = (t % 0.246) / 0.246 - 0.5
        xy = np.column_stack((drift, drift * 0.5 + rng.normal(0, 0.01, len(t))))
        raw = stellar + 1350.0 * drift**2 + 719.0 * drift
        data[campaign] = (t, np.column_stack((stellar, pointing(t, raw, xy))))
    row = dict(epic="fake", tic="none", mass="0.81", radius="0.86", periods="3.3824")
    predictions, windows = predict(row, data)
    trial = predictions[0]
    print(trial)
    assert trial["sign"] == 1 and trial["rank"] == 1
    assert abs(trial["period"] - p) < 0.00020
    for x in (e, e + 510 * p):
        dt = (x - trial["epoch"] + trial["period"] / 2) % trial["period"] - trial[
            "period"
        ] / 2
        print("timing discrepancy in minutes", round(1440 * dt, 2))
        assert abs(dt) < 0.075


if __name__ == "__main__":
    validate()
    injection()
