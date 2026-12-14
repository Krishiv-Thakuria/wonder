"""Discovery and prospective last-sector scoring on a fixed star list."""

import numpy as np, sys, time, pathlib, traceback
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from concurrent.futures import ProcessPoolExecutor
from fetch import fetch


def binlc(name):
    for retry in range(3):
        if not pathlib.Path(name).exists():
            time.sleep(1 + retry * 4)
            fetch(
                "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                + name
            )
        if pathlib.Path(name).exists():
            break
    with fits.open(name) as f:
        a = f[1].data
        ok = (a["QUALITY"] == 0) & np.isfinite(a["PDCSAP_FLUX"])
        t = a["TIME"][ok]
        y = a["PDCSAP_FLUX"][ok].astype(float)
    i = ((t - t[0]) * 144).astype(int)
    n = np.bincount(i)
    g = n >= 3
    t, y = [np.bincount(i, v)[g] / n[g] for v in (t, y)]
    y = 1e6 * (y / median_filter(y, 173, mode="reflect") - 1)
    s = np.median(abs(y - np.median(y))) * 1.4826
    keep = (y < 5 * s) & (y > -15 * s)
    return np.array([t[keep], y[keep], np.full(keep.sum(), s)])


def score(a, p, e, d):
    t, y, s = a
    j = np.round((t - e) / p)
    k = abs(t - e - j * p) < d / 2
    ns, ct = np.unique(j[k], return_counts=True)
    k &= np.isin(j, ns[ct >= max(3, 72 * d)])
    if not k.any():
        return [0, 0, 0]
    w = s[k] ** -2
    dep = -np.sum(w * y[k]) / w.sum()
    return [len(np.unique(j[k])), dep, dep * np.sqrt(w.sum())]


def run(row):
    k, noise, mag, names = row.split()
    dest = pathlib.Path(k + ".out")
    if dest.exists():
        return
    try:
        data = [binlc(name) for name in names.split(",")]
        train = np.hstack(data[:-1])
        test = data[-1]
        t, y, s = train
        bls = BoxLeastSquares(t, y, s)
        freq = np.arange(1 / 30, 1 / 1.25, 0.06 / (5 * np.ptp(t)))
        b = bls.power(
            1 / freq, [0.06, 0.10, 0.15, 0.20, 0.25], oversample=5, objective="snr"
        )
        power = b.power.copy()
        lines = []
        for _ in range(6):
            i = np.argmax(power)
            p, e, d = b.period[i], b.transit_time[i], b.duration[i]
            power[abs(freq - freq[i]) < 0.5 / np.ptp(t)] = -np.inf
            vals = [
                int(k),
                p,
                e,
                d,
                b.power[i],
                *score(train, p, e, d),
                *score(test, p, e, d),
                *score(np.hstack(data), p, e + p / 2, d),
            ]
            lines.append(",".join("%.10g" % v for v in vals))
        dest.write_text("\n".join(lines) + "\n")
        print(k, lines[0], flush=True)
    except Exception:
        traceback.print_exc()


if __name__ == "__main__":
    rows = pathlib.Path(sys.argv[1]).read_text().splitlines()
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, rows[: int(sys.argv[2])]))
