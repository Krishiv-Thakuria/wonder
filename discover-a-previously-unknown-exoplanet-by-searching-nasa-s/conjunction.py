"""Search for large individual dips near the circular RV ephemeris."""

import io, zipfile, csv, glob
from pathlib import Path
import requests
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.stats import binned_statistic


def get106():
    dest = Path("rv106.zip")
    if not dest.exists():
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.084069&dec=-33.450155&x=11&y=11&units=px&sector=106",
            timeout=180,
        )
        r.raise_for_status()
        dest.write_bytes(r.content)
    z = zipfile.ZipFile(dest)
    a = fits.open(io.BytesIO(z.read(z.namelist()[0])))[1].data
    good = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
    cube = a["FLUX"][good].astype(float)
    y, x = np.indices((11, 11))
    dist = np.hypot(x - 5.4, y - 5.5)
    bg = np.nanmedian(cube[:, dist > 5], axis=1)
    flux = (cube[:, dist < 3.5] - bg[:, None]).sum(axis=1)
    return a["TIME"][good], flux / np.nanmedian(flux)


def series():
    for f in sorted(glob.glob("hlsp_qlp*178170409*fits")):
        h = fits.open(f)
        a = h[1].data
        m = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        yield (
            int(h[0].header["SECTOR"]),
            a["TIME"][m],
            a["DET_FLUX" if "DET_FLUX" in a.names else "KSPSAP_FLUX"][m].astype(float),
        )
    yield 106, *get106()


def scan():
    out = []
    windows = list(csv.DictReader(open("windows.csv")))
    for s, t, f in series():
        w = min(windows, key=lambda r: abs(float(r["BTJD50"]) - np.nanmedian(t)))
        lo, c, hi = [float(w["BTJD" + k]) for k in ["16", "50", "84"]]
        keep = np.isfinite(f) & (abs(f - 1) < 0.02)
        t = t[keep]
        f = f[keep]
        if not len(t) or lo > max(t) or hi < min(t):
            continue
        edges = np.arange(t.min(), t.max() + 1 / 48, 1 / 48)
        x = edges[:-1] + 1 / 96
        y = (binned_statistic(t, f, "median", bins=edges)[0] - 1) * 1e6
        for hours in [3, 5, 8]:
            d = hours / 24
            dep = []
            for mid in x:
                z = (x - mid) / d
                groups = [
                    y[(z > l) & (z < h) & np.isfinite(y)]
                    for l, h in [(-1.75, -0.7), (-0.5, 0.5), (0.7, 1.75)]
                ]
                if min(map(len, groups)) < int(hours * 1.4):
                    dep.append(np.nan)
                    continue
                a, b, r = map(np.median, groups)
                dep.append((a + r) / 2 - b)
            dep = np.array(dep)
            m = (x >= lo) & (x <= hi) & np.isfinite(dep)
            if not m.any():
                continue
            scatter = 1.4826 * np.nanmedian(abs(dep - np.nanmedian(dep)))
            j = np.argmax(np.where(m, dep, -np.inf))
            out.append(
                dict(
                    sector=s,
                    hours=hours,
                    cycle=w["cycle"],
                    predicted=c,
                    observed=x[j],
                    best_ppm=dep[j],
                    scatter=scatter,
                    ratio=dep[j] / scatter,
                    coverage=m.sum() / 48 / (hi - lo),
                )
            )
            print(
                s,
                hours,
                round(x[j], 3),
                round(dep[j]),
                round(scatter),
                round(dep[j] / scatter, 2),
                round(out[-1]["coverage"], 2),
            )
    with open("conjunctions.csv", "w") as stream:
        tab = csv.DictWriter(stream, fieldnames=out[0], lineterminator="\n")
        tab.writeheader()
        tab.writerows(out)


if __name__ == "__main__":
    scan()
