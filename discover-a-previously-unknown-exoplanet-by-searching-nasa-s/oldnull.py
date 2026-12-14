"""Phase randomization preserving the old observations and entire local period scan."""

import numpy as np
from measure import load

E = 4187.952096232565
D = 3.7714285714285722 / 24
P = np.linspace(9.94, 10.04, 2001)


def curve(a, col):
    t = a[:, 0]
    clean = abs((t - 1398.33255 + 14.448151) % 28.896302 - 14.448151) > 0.37
    t = t[clean]
    y = a[clean, col]
    # Symmetric local baseline. Keep at least 70 percent of each interval.
    start = t.min() - 1
    grid = np.arange(start, t.max() + 1, 1 / 360)
    sums = np.r_[0, np.cumsum(y)]

    def mean(x, y):
        i, j = np.searchsorted(t, [grid + x, grid + y])
        return np.where(
            j - i > 0.7 * 720 * (y - x),
            (sums[j] - sums[i]) / np.maximum(1, j - i),
            np.nan,
        )

    vals = 0.5 * (mean(-0.35, -0.15) + mean(0.15, 0.35)) - mean(-D / 2, D / 2)
    # Precompute the centers of all possible cycles across trial period and phase.
    n = np.arange(
        np.floor((t.min() - E - 6) / 9.94), np.ceil((t.max() - E + 6) / 10.04) + 1
    )
    centers = (E - start + n[:, None] * P) * 360
    centers = centers[(centers.max(1) > -2000) & (centers.min(1) < len(grid) + 2000)]

    def trial(delta):
        scores = np.zeros((len(delta), len(P)))
        counts = np.zeros_like(scores)
        for c in centers:
            i = np.rint(c + delta[:, None] * 360).astype(int)
            dep = vals[np.clip(i, 0, len(vals) - 1)]
            scores += np.nan_to_num(dep)
            counts += np.isfinite(dep)
        return scores, counts

    return trial


def run(a, col):
    first, second = [curve(a[a[:, 1] == s], col) for s in [3, 30]]

    def statistic(delta):
        v, n = first(delta[:, 0])
        w, m = second(delta[:, 1])
        good = (n >= 2) & (m >= 2)
        return np.where(good, (v + w) / np.sqrt(np.maximum(1, n + m)), -np.inf)

    actual = statistic(np.zeros((1, 2)))[0]
    j = actual.argmax()
    for which in [first, second]:
        v, n = which(np.zeros(1))
        k = abs(P - 9.99515).argmin()
        print("count and mean at 9.99515", n[0, k], v[0, k] / n[0, k])

    print(
        "flux,period,score,original",
        col,
        P[j],
        actual[j],
        actual[abs(P - 9.98975228).argmin()],
        flush=True,
    )
    rng = np.random.default_rng(452361)
    simulated = np.concatenate(
        [statistic(rng.uniform(-5, 5, (50, 2))).max(1) for _ in range(200)]
    )
    viable = np.isfinite(simulated)
    print(
        "valid,exceed,quantiles",
        viable.sum(),
        sum(simulated >= actual[j]),
        np.percentile(simulated[viable], [50, 95, 99, 99.9]),
        flush=True,
    )


if __name__ == "__main__":
    a = load("146282666")
    for col in [2, 3]:
        run(a, col)
