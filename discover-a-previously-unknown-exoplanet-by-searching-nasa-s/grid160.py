"""Repeat the offset search inside each shifted schedule for TIC 160191930."""

import controls160 as c
from controls160 import np, glob, shift

grid = np.array([(x, y) for x in range(-30, 31, 5) for y in range(-30, 31, 5)])


def estimate(row):
    s, n, image, keep, R, y, err, r = row
    w = err**-2
    templates = np.array(
        [shift(image, [dy, dx], order=3)[keep] * 1e-6 for dx, dy in grid @ R.T]
    )
    templates -= np.average(templates, axis=1, weights=w)[:, None]
    a = templates * w
    v = np.column_stack((a @ y, (templates * a).sum(1), a @ (image[keep] * 1e-6)))
    return np.r_[v.ravel(), 1]


if __name__ == "__main__":
    c.estimate = estimate
    rng = np.random.default_rng(902)
    archive = [
        c.generate(f, 3 * len(grid) + 1)
        for f in sorted(glob.glob("*0160191930-*_tp.fits"))
    ]
    center = np.where((grid == 0).all(1))[0][0]
    for depth in [0, 150]:
        gains = []
        for step in range(50):
            sums = sum(
                np.vstack((x, b[rng.integers(len(b), size=1000)])) for x, b in archive
            )
            l, h, k = sums[:, :-1].reshape(len(sums), len(grid), 3).transpose(2, 0, 1)
            l[1:] += depth * k[1:]
            score = np.maximum(l, 0) ** 2 / h
            gain = score.max(1) - score[:, center]
            gains.extend(gain[1:])
        i = score[0].argmax()
        print("observed offset", grid[i], "ppm", l[0, i] / h[0, i], "gain", gain[0])
        print(
            "injected depth, >= observed, 50 90 95 99%",
            depth,
            np.sum(np.array(gains) >= gain[0]),
            np.percentile(gains, [50, 90, 95, 99]),
        )
