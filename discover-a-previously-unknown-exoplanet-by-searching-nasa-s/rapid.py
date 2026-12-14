"""Test preannounced TIC 381614400 extrapolation across observing campaigns."""

import glob, sys, os
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from measure import load
from sweep import fetch
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

trial = [(0.7386152204656976, 4046.2372186535326), (0.7385730, 4046.24)]


def series():
    for f in sorted(glob.glob("*381614400*_llc.fits")):
        a = fits.getdata(f, 1)
        t = a["TIME"]
        y = a["KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"].astype(
            float
        )
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
        yield (
            int(f.split("_s0")[1].split("-")[0]),
            t[ok],
            1e6 * (y[ok] / np.median(y[ok]) - 1),
        )
    a = load("381614400")
    for s in np.unique(a[:, 1]):
        b = a[a[:, 1] == s]
        yield int(s), b[:, 0], b[:, 2]


def score(t, y, p, e, d=0.12):
    y = y.copy()
    y[abs(y) > 6 * np.median(abs(y)) * 1.4826] = np.nan
    out = []
    j = np.rint((t - e) / p)
    for n in np.unique(j):
        u = t - e - n * p

        def val(lo, hi):
            v = y[(u > lo) & (u < hi)]
            return np.nanmean(v) if np.isfinite(v).sum() >= 3 else np.nan

        dep = 0.5 * (val(-0.25, -0.10) + val(0.10, 0.25)) - val(-d / 2, d / 2)
        if np.isfinite(dep):
            out.append([n, dep])
    return np.array(out).reshape(-1, 2)


def show(z):
    return np.round([len(z), z.mean(), z.std(ddof=1) / np.sqrt(len(z)), sum(z > 0)], 1)


if __name__ == "__main__":
    if "--download" in sys.argv:
        import time

        row = next(
            r
            for r in Path("batch.tsv").read_text().splitlines()
            if r.startswith("381614400\t")
        )
        for name in row.split()[3].split(","):
            time.sleep(1)
            fetch(
                "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                + name
            )
    rows = list(series())
    for p, e in trial:
        print(p)
        q = []
        for s, t, y in rows:
            z = score(t, y, p, e)
            print(s, show(z[:, 1]))
            q.append(z)
        z = np.vstack(q)
        print("even/odd", show(z[z[:, 0] % 2 == 0, 1]), show(z[z[:, 0] % 2 == 1, 1]))
    fig, axs = plt.subplots(
        len(rows),
        1,
        figsize=(8, len(rows) * 1.55),
        sharex=True,
        layout="constrained",
        squeeze=False,
    )
    for ax, (s, t, y) in zip(axs[:, 0], rows):
        x = (t - e + p / 2) % p / p - 0.5
        for i in range(32):
            z = y[(x >= i / 32 - 0.5) & (x < (i + 1) / 32 - 0.5)]
            z = z[abs(z) < 1500]
            if len(z) > 3:
                ax.errorbar(
                    (i + 0.5) / 32 - 0.5,
                    z.mean(),
                    z.std() / np.sqrt(len(z)),
                    fmt="o",
                    ms=2,
                    color="#175e82",
                )
        ax.axvspan(-0.06 / p, 0.06 / p, color="#fff0d9")
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_ylabel("S" + str(s))
    axs[-1, 0].set_xlabel("Orbital phase at 0.738573 days")
    fig.suptitle("TIC 381614400   /   relative light in parts per million")
    fig.savefig("rapid.png", dpi=150)
