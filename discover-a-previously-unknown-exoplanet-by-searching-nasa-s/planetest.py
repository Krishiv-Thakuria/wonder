"""Validate event indices by direct enumeration and compare C++ sums against NumPy."""

from planescan import best, grid, D, tick, fields, np
from planeeval import positions
from planeshape import test


def main():
    rng = np.random.default_rng(616159)
    for k in range(10):
        pix = np.arange(190017, 190017 + int(rng.integers(200, 4800)))
        ep = rng.integers(177515, 198172)
        p = rng.uniform(80, 6200)
        phase = np.r_[0.0, rng.random(100)]
        a = [[] for _ in phase]
        for where, ix in positions(pix, ep, p, phase):
            for w, i in zip(where, ix):
                a[w].append(i)
        for row, offset in zip(a, phase):
            ii = (
                np.floor(ep + (np.arange(-800, 801) + offset) * p + 0.5).astype(int)
                - pix[0]
            )
            assert np.array_equal(ii[(ii >= 0) & (ii < len(pix))], row)
    trial = grid(fields()[0], 440)
    g = trial[rng.choice(len(trial), 80, replace=False)]
    z = rng.standard_normal((len(D), 35001)).astype("f4")
    z[:, 2001:14992] = 0
    z[:, 28650:] = 0
    for (p, j), out in zip(g, best(g, z)):
        count = int(np.ceil(p / tick))
        idx = (
            np.arange(count)[None, :]
            + np.floor(
                np.arange(int(np.ceil(z.shape[1] * tick / p)) + 1) * p / tick + 0.5
            ).astype(int)[:, None]
        )
        x = np.where(idx < z.shape[1], z[int(j), np.minimum(idx, z.shape[1] - 1)], 0)
        n = np.count_nonzero(x, axis=0)
        val = np.where(n >= 6, x.sum(axis=0) / np.sqrt(np.maximum(1, n)), 0.0)
        for sign, k in [(1, 0), (-1, 3)]:
            assert abs(max((sign * val).max(), 0) - out[k]) < 2e-5
            if out[k] > 0:
                assert (
                    abs(val[int(out[k + 1])] * sign - out[k]) < 2e-5
                    and n[int(out[k + 1])] == out[k + 2]
                )
    print("passed 1010 shifted grids and both signs on 80 periods")
    test()


if __name__ == "__main__":
    main()
