"""Look for isolated long-period transit events in twenty-minute bins.
Both signs are processed identically. A hard cadence mask removes most gap edges.
"""

from pathlib import Path
import sys, csv
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor
from measure import write


def mad(x):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x)))


def binned(name):
    with fits.open(name) as h:
        sector = h[0].header["SECTOR"]
        a = h[1].data
        good = (a["QUALITY"] == 0) & np.isfinite(
            a["TIME"] + a["PDCSAP_FLUX"] + a["SAP_FLUX"]
        )
        t = a["TIME"][good]
        j = np.rint((t - t[0]) * 720).astype(int) // 10
        n = np.bincount(j)
        y = []
        for key in ["PDCSAP_FLUX", "SAP_FLUX"]:
            z = a[key][good].astype(float)
            z = 1e6 * (z / np.median(z) - 1)
            # Winsorize individual anomalous samples about their running local median.
            med = median_filter(z, 17)
            sig = mad(z - med)
            z = med + np.clip(z - med, -6 * sig, 6 * sig)
            y.append(
                np.where(n >= 7, np.bincount(j, weights=z) / np.maximum(n, 1), np.nan)
            )
        return sector, t[0] + (np.arange(len(n)) * 10 + 4.5) / 720, np.array(y)


def stat(y, n):
    # Mean in n bins compared with equal flanks. Leave a gap at either contact.
    f = np.nancumsum(np.pad(y, ((0, 0), (1, 0))), axis=1)
    c = np.r_[0, np.cumsum(np.isfinite(y[0]))]

    def window(delta):
        l = np.clip(np.arange(y.shape[1]) - n // 2 + delta, 0, y.shape[1])
        r = np.clip(l + n, 0, y.shape[1])
        m = c[r] - c[l]
        return np.where(m >= 0.85 * n, (f[:, r] - f[:, l]) / np.maximum(m, 1), np.nan)

    step = n + max(1, n // 4)
    lo, mid, hi = window(-step), window(0), window(step)
    z = (lo + hi) * 0.5 - mid
    z[:, : 2 * n] = np.nan
    z[:, -2 * n :] = np.nan
    return z, hi - lo


def run(name):
    key = name.split("-")[2]
    dest = Path("isolated") / (name + ".csv")
    if dest.exists():
        return
    s, t, y = binned(name)
    rows = []
    for n in [6, 10, 15, 21, 28, 36]:
        z, slope = stat(y, n)
        scale = mad(z[0])
        raw = mad(z[1])
        score = z[0] / scale
        for sign in [1, -1]:
            peaks = find_peaks(np.nan_to_num(score) * sign, height=3.0, distance=n)[0]
            for i in peaks:
                if not np.isfinite(score[i]):
                    continue
                if abs(slope[0, i]) > abs(z[0, i]) * 1.5:
                    continue
                if z[1, i] * sign < 0:
                    continue
                # Evaluate the early and late halves of this window.
                h = y[0, i - n // 2 : i - n // 2 + n]
                asym = abs(np.nanmean(h[: n // 2]) - np.nanmean(h[n // 2 :]))
                if asym > abs(z[0, i]):
                    continue
                rows.append(
                    dict(
                        tic=int(key),
                        sector=s,
                        sign=sign,
                        t=t[i],
                        d=n / 72,
                        depth=sign * z[0, i],
                        sap=sign * z[1, i],
                        score=sign * score[i],
                        raw=sign * z[1, i] / raw,
                    )
                )
    rows.sort(key=lambda r: r["score"], reverse=True)
    out = []
    for r in rows:
        if not any(abs(r["t"] - v["t"]) < max(r["d"], v["d"]) for v in out):
            out.append(r)
    if out:
        write(str(dest), out)
    else:
        dest.write_text("")


if __name__ == "__main__":
    rows = (
        Path(sys.argv[1]).read_text().splitlines()[int(sys.argv[2]) : int(sys.argv[3])]
    )
    names = [n for r in rows for n in r.split()[-1].split(",")]
    Path("isolated").mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        for j, _ in enumerate(pool.map(run, names)):
            if j % 100 == 0:
                print(j, len(names), flush=True)
