"""Compare the target image and a displaced template under shifted transit times."""

import image160 as im
from test160 import P, E, np, glob, write
from scipy.ndimage import shift


def estimate(row):
    s, n, image, keep, R, y, err, r = row

    def stats(east, north):
        dx, dy = R @ [east, north]
        a = shift(image, [dy, dx], order=3)[keep] * 1e-6
        w = err**-2
        a -= np.average(a, weights=w)
        return [np.dot(w * a, y), np.dot(w * a, a), np.dot(w * a, image[keep]) * 1e-6]

    return np.array(
        stats(0, 0)
        + stats(-11.74, -4.43)
        + [1e6 * y[r < 2.7].sum() / image[keep][r < 2.7].sum(), 1]
    )


def generate(f, size=8):
    original = im.read
    block = original(f)
    im.read = lambda _: block

    def run(offset):
        im.E = E + offset
        a = [estimate(x) for x in im.frames(f, True)]
        return np.sum(a, axis=0) if a else np.zeros(size)

    observed = run(0)
    alt = np.array([run(offset) for offset in np.linspace(0.2, P - 0.2, 300)])
    valid = alt[alt[:, -1] == observed[-1]]
    im.read = original
    im.E = E
    print(block[0], int(observed[-1]), len(valid), flush=True)
    return observed, valid


def analyze(x, inject):
    l, h, k, r, b, g, v, n = x.T
    l = l + inject * k
    r = r + inject * g
    q = np.maximum(r, 0) ** 2 / b - np.maximum(l, 0) ** 2 / h
    return np.array([l / h, r / b, q, v / n + inject]).T


if __name__ == "__main__":
    rng = np.random.default_rng(902)
    totals = np.zeros((50001, 8))
    for f in sorted(glob.glob("*0160191930-*_tp.fits")):
        a, b = generate(f)
        totals[0] += a
        totals[1:] += b[rng.integers(len(b), size=len(totals) - 1)]
    obs = analyze(totals, 0)[0]
    print("target depth, displaced depth, gain, 2.7 aperture", obs)
    for depth in [0, 150]:
        a = analyze(totals[1:], depth)
        print(
            depth,
            "quantiles",
            np.percentile(a, [5, 50, 95], axis=0).round(2),
            "greater or equal",
            (a >= obs).sum(0),
        )
