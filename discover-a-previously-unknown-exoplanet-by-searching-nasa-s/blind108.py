"""Independent long-period scan of optimal aperture sums for Kepler-484."""

from pixel108 import read, np, P, E
from scipy.ndimage import median_filter
from astropy.timeseries import BoxLeastSquares
from measure import write


def light(width=39):
    blocks = []
    for t, f, _ in read():
        y = 1e6 * (f.sum(1) / np.median(f.sum(1)) - 1)
        for sub in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.08)[0] + 1):
            if len(sub) < width:
                continue
            v = y[sub] - median_filter(y[sub], width, mode="reflect")
            scale = 1.4826 * np.median(abs(v - np.median(v)))
            ok = abs(v) < 5 * scale
            blocks.append(np.array([t[sub][ok], v[ok], v[ok] * 0 + scale]))
    return np.hstack(blocks)


def scan(t, y, s, sign=1):
    grid = np.exp(np.arange(np.log(30.0), np.log(160.0), 0.029 / np.ptp(t)))
    power = BoxLeastSquares(t, y * sign, s).power(
        grid, [0.09, 0.13, 0.17, 0.21, 0.25, 0.30, 0.36], objective="snr", oversample=6
    )
    rows = []
    for i in np.argsort(-power.power):
        p, d, e = power.period[i], power.duration[i], power.transit_time[i]
        if any(abs(p / q["period"] - 1) < 0.0009 for q in rows):
            continue
        n = np.rint((t - e) / p)
        x = abs(t - e - n * p)
        mid = x < d / 2
        sel = n[mid]
        values = -sign * y[mid]
        means = [
            values[sel == v].mean()
            for v in np.unique(sel)
            if sum(sel == v) >= 0.56 * d * 48
        ]
        if len(means) < 6:
            continue
        rows.append(
            dict(
                sign=sign,
                period=p,
                epoch=e,
                width=d,
                score=power.power[i],
                n=len(means),
                pos=sum(z > 0 for z in means),
                ppm=np.mean(means),
                median=np.median(means),
                drift=abs((E - e + p / 2) % p - p / 2),
            )
        )
        if len(rows) >= 40:
            break
    return rows


if __name__ == "__main__":
    for w in [39, 57, 81]:
        t, y, s = light(w)
        print(w, len(t), flush=True)
        out = []
        for sign in [1, -1]:
            a = scan(t, y, s, sign)
            for i, q in enumerate(a):
                if i < 3 or abs(q["period"] - P) < 0.03:
                    print(i + 1, np.round(list(q.values()), 4), flush=True)
            out += a
        write("blind108_" + str(w) + ".csv", out)
