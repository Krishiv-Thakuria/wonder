"""Assess missing predictions, partial transits and dependence on individual cadences."""

from pixel108 import read, P, E, D, np


def go():
    data = list(read())
    for n in range(-6, 8):
        c = E + n * P
        t, f = min(data, key=lambda z: min(abs(z[0] - c)))[:2]
        x = t - c
        y = f.sum(1)
        mid = abs(x) < D / 2
        side = (abs(x) > 0.15) & (abs(x) < 0.55)
        if not mid.any() or min(sum(side & (x < 0)), sum(side & (x > 0))) < 4:
            print(n, "insufficient", mid.sum(), round(min(abs(x)), 3))
            continue
        r = []
        for deg in [1, 2]:
            baseline = np.polyval(np.polyfit(x[side], y[side], deg), x)
            v = 1e6 * (1 - y[mid] / baseline[mid])
            r.append(
                [
                    np.mean(v),
                    np.median(v),
                    np.mean(np.sort(v)[:-1]) if len(v) > 1 else np.nan,
                ]
            )
        print(
            n,
            mid.sum(),
            np.round(r).astype(float).ravel(),
            "series",
            np.round(v).astype(int),
        )


if __name__ == "__main__":
    go()
