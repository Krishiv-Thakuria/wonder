"""Fit a timing correction on separated years, then predict the intervening seasons."""

from earlier_test import inputs, frozen, Path, np, test
from companions import evidence
import glob, sys


def series(k, lo, hi):
    names = sorted(
        f
        for f in glob.glob("tess*0" + k + "-*lc.fits")
        if lo <= int(f.split("-")[1][1:]) <= hi
    )
    print(k, lo, hi, len(names), "files")
    return inputs(k, names)[0] if names else None


def grid(t, y, s, ep, p, d):
    # Use event windows centered on transit vs adjacent intervals. Require coverage.
    trials = np.arange(-600, 601) * 0.00002 + p
    n = np.arange(
        np.floor((t.min() - ep) / trials.min()) - 1,
        np.ceil((t.max() - ep) / trials.min()) + 2,
    )
    centers = ep + trials[:, None] * n
    acc = np.r_[0.0, np.cumsum(y / s**2)]
    w = np.r_[0.0, np.cumsum(1 / s**2)]

    def window(a, b):
        i, j = np.searchsorted(t, centers + a * d), np.searchsorted(t, centers + b * d)
        weight = np.maximum(w[j] - w[i], 1.0e-14)
        return (acc[j] - acc[i]) / weight, 1 / weight, (j - i) > 0.6 * (b - a) * 144 * d

    x, v, q = window(-0.5, 0.5)
    l, u, r = window(-1.85, -0.70)
    h, z, b = window(0.70, 1.85)
    weights = (q & r & b) / (v + 0.25 * (u + z))
    diff = (l + h) / 2 - x
    val = (weights * diff).sum(1) / np.sqrt(np.maximum(weights.sum(1), 1e-12))
    return trials, val


def run(k):
    r = frozen(k)
    p, e, d = [float(r[z]) for z in ["period", "epoch", "width"]]
    print("original", p, e, d)
    early = series(k, 14, 26)
    recent = series(k, 70, 96)
    for label, a in [
        ("early", early),
        ("recent", recent),
        ("combined", np.hstack((early, recent))),
    ]:
        idx = np.argsort(a[0])
        trials, values = grid(*a[:, idx], e, p, d)
        best = trials[values.argmax()]
        print(
            label,
            "best period, score, brightening score",
            best,
            round(values.max(), 2),
            round(-values.min(), 2),
        )
    for label, a in [
        ("early", early),
        ("recent", recent),
        ("middle", series(k, 27, 60)),
    ]:
        if a is None:
            continue
        for u in (p, best):
            print(
                label,
                u,
                np.round(test(a, u, e, d, 1), 3),
                "half",
                np.round(test(a, u, e + u / 2, d, 1), 2),
            )


if __name__ == "__main__":
    for k in sys.argv[1:]:
        run(k)
