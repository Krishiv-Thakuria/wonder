"""Suppress common artifacts and strong sinusoidal variability before re-search."""

import numpy as np, sys, time
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from pathlib import Path
from scipy.ndimage import median_filter
from scipy.signal import fftconvolve
from scipy.fft import rfft, rfftfreq, next_fast_len
from concurrent.futures import ProcessPoolExecutor
from measure import write


def mad(x):
    return np.nanmedian(np.abs(x - np.nanmedian(x))) * 1.4826


def uniform(name):
    with fits.open(name) as h:
        a = h[1].data
        keep = (a["QUALITY"] == 0) & np.isfinite(a["TIME"] + a["PDCSAP_FLUX"])
        tick = a["CADENCENO"][keep] // 5
        start = tick.min()
        i = tick - start
        count = np.bincount(i)
        good = count >= 3
        t, y = [
            np.bincount(i, a[k][keep].astype(float))[good] / count[good]
            for k in ["TIME", "PDCSAP_FLUX"]
        ]
        y = 1e6 * (y / np.median(y) - 1)
        return np.where(good)[0] + start, t, y


def sector(names):
    # Align by detector cadence number, independently of light-travel correction.
    raw = [uniform(name) for name in names]
    low = min(k.min() for k, t, y in raw)
    high = max(k.max() for k, t, y in raw)
    X = np.full((len(raw), high - low + 1), np.nan)
    for i, (k, t, y) in enumerate(raw):
        z = y - median_filter(y, 181, mode="reflect")
        X[i, k - low] = z / max(1, mad(z))
    ok = np.isfinite(X).sum(0) >= len(X) * 0.55
    ref = np.nanmedian(X[:, ok], axis=0)
    bad = abs(ref) > max(0.65, 5 * mad(ref))
    ok[np.where(ok)[0][bad]] = False
    print("stars, rejected common bins", len(names), bad.sum(), flush=True)
    for i, name in enumerate(names):
        k, t, y = raw[i]
        mask = ok[k - low] & np.isfinite(X[i, k - low])
        noise = max(1, mad(y - median_filter(y, 181, mode="reflect")))
        # Exclude the target from the reference used in regression.
        common = np.nanmedian(np.delete(X[:, k[mask] - low], i, axis=0), axis=0)
        z = X[i, k[mask] - low]
        coeff = np.clip((common @ np.clip(z, -3, 3)) / max(common @ common, 1), -1, 2)
        np.save(
            "group/" + name + ".npy",
            np.array([k[mask], t[mask], noise * (z - coeff * common)]),
        )


def whiten(name):
    k, t, y = np.load("group/" + name + ".npy")
    i = (k - k.min()).astype(int)
    grid = np.zeros(i.max() + 1)
    n = next_fast_len(len(grid) * 6)
    f = rfftfreq(n, 1 / 144)
    # A wave is removed only when it has a strong Fourier peak outside obvious dips.
    modes = []
    for _ in range(10):
        sigma = mad(y)
        grid[i] = np.clip(y, -3 * sigma, 3 * sigma)
        amp = np.abs(rfft(grid, n))
        amp[(f < 0.55) | (f > 70)] = 0
        j = np.argmax(amp)
        if amp[j] / (sigma * np.sqrt(len(y) / 2)) < 7:
            break
        omega = 2 * np.pi * f[j] * (t - t[0])
        mat = np.column_stack([np.cos(omega), np.sin(omega)])
        y -= mat @ np.linalg.lstsq(mat, grid[i], rcond=None)[0]
        modes.append(f[j])
    # Avoid claiming missing-data edges as isolated dips.
    valid = np.zeros(len(grid))
    valid[i] = 1
    frac = fftconvolve(valid, np.ones(49) / 49, mode="same")[i]
    sigma = mad(y)
    keep = (frac > 0.84) & (abs(y) < 7 * sigma)
    return np.array([t[keep], y[keep], np.full(sum(keep), sigma)]), len(modes)


def evidence(a, p, e, d):
    t, y, s = a
    j = np.rint((t - e) / p)
    dt = (t - e - j * p) / d
    use = abs(dt) < 1.85
    if not np.any(use):
        return [0, 0, 0, 0, 0]
    b = j[use].astype(int)
    b -= b.min()
    mid = abs(dt[use]) < 0.5
    left = dt[use] < -0.7
    right = dt[use] > 0.7

    def sums(m):
        weight = np.bincount(b, weights=m / s[use] ** 2)
        val = np.bincount(b, weights=m * y[use] / s[use] ** 2)
        n = np.bincount(b, weights=m)
        return val / np.maximum(weight, 1e-15), 1 / np.maximum(weight, 1e-15), n

    m, mv, mn = sums(mid)
    l, lv, ln = sums(left)
    r, rv, rn = sums(right)
    good = (mn >= d * 95) & (ln >= d * 60) & (rn >= d * 60)
    z = ((l + r) / 2 - m)[good]
    var = (mv + (lv + rv) / 4)[good]
    if len(z) < 2:
        return [len(z), 0, 0, 0, 0]
    score = (z / var).sum() / np.sqrt((1 / var).sum())
    return [
        len(z),
        np.sum(z > 0),
        np.mean(z),
        score,
        np.mean(z) * np.sqrt(len(z)) / max(1, np.std(z, ddof=1)),
    ]


def scan(row):
    k, _, _, names = row.split()
    dest = Path("group/" + k + ".csv")
    if dest.exists():
        return
    blocks, waves = zip(*(whiten(name) for name in names.split(",")))
    a = np.hstack(blocks)
    t, y, s = a
    freq = np.arange(1 / 32, 1 / 0.65, 0.065 / (4 * np.ptp(t)))
    bls = BoxLeastSquares(t, y, s)
    out = []
    for sign in [1, -1]:
        b = BoxLeastSquares(t, sign * y, s).power(
            1 / freq, [0.055, 0.083, 0.125, 0.17, 0.22], oversample=4, objective="snr"
        )
        power = b.power.copy()
        for _ in range(10):
            j = np.argmax(power)
            power[abs(freq - freq[j]) < 0.4 / np.ptp(t)] = -np.inf
            p, e, d = b.period[j], b.transit_time[j], b.duration[j]
            if d / p > 0.095:
                continue
            q = a * np.array([1, sign, 1])[:, None]
            n, pos, depth, score, even = evidence(q, p, e, d)
            if n < 4:
                continue
            h = evidence(q, p, e + p / 2, d)[3]
            out.append(
                dict(
                    tic=k,
                    sign=sign,
                    period=p,
                    epoch=e,
                    width=d,
                    waves=sum(waves),
                    peak=b.power[j],
                    events=n,
                    positive=pos,
                    depth=depth,
                    local=score,
                    scatter=even,
                    half=h,
                )
            )
    if out:
        write(str(dest), out)
    else:
        dest.write_text("")
    print(k, len(out), flush=True)


if __name__ == "__main__":
    rows = (
        Path(sys.argv[1]).read_text().splitlines()[int(sys.argv[2]) : int(sys.argv[3])]
    )
    Path("group").mkdir(exist_ok=True)
    names = [n for row in rows for n in row.split()[-1].split(",")]
    for sec in range(98, 110):
        files = [n for n in names if f"-s{sec:04d}-" in n]
        if files:
            sector(files)
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(scan, rows))
