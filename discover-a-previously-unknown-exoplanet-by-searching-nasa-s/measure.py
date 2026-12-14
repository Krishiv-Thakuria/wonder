"""Event-wise depth and displacement tests for public SPOC triggers."""

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
import glob, csv


def load(k):
    data = []
    for f in sorted(glob.glob(f"*-{int(k):016d}-*_lc.fits")):
        with fits.open(f) as h:
            a = h[1].data
            good = (a["QUALITY"] == 0) & np.isfinite(
                a["PDCSAP_FLUX"] + a["TIME"] + a["SAP_FLUX"]
            )
            a = a[good]
            if len(a) < 500:
                continue
            t = a["TIME"].astype(float)
            values = [
                a[x].astype(float)
                for x in ["PDCSAP_FLUX", "SAP_FLUX", "MOM_CENTR1", "MOM_CENTR2"]
            ]
            data.append(
                np.column_stack(
                    [t, t * 0 + h[0].header["SECTOR"]]
                    + [(v / np.nanmedian(v) - 1) * 1e6 for v in values[:2]]
                    + [v * 21000 for v in values[2:]]
                )
            )
    return np.vstack(data) if data else np.empty((0, 6))


def events(a, p, t0, d):
    t = a[:, 0]
    cycle = np.rint((t - t0) / p).astype(int)
    out = []
    for n in np.unique(cycle):
        x = (t - t0 - n * p) / d
        masks = [
            (x > lo) & (x < hi)
            for lo, hi in [(-1.6, -0.65), (-0.32, 0.32), (0.65, 1.6)]
        ]
        if min(m.sum() for m in masks) < max(5, d * 720 * 0.28):
            continue
        l, c, r = [np.nanmedian(a[m, 2:], axis=0) for m in masks]
        out.append([n, np.median(a[masks[1], 1]), *((l + r) / 2 - c)])
    return np.array(out).reshape(-1, 6)


def stat(x):
    if len(x) < 2:
        return np.nan, np.nan
    return np.mean(x), np.std(x, ddof=1) / np.sqrt(len(x))


def survey(targets):
    out = []
    for k in targets:
        a = load(k)
        if not len(a):
            continue
        r = targets[k]
        p, t0, d = [float(r["tce_" + i]) for i in ["period", "time0bt", "duration"]]
        d /= 24
        e = events(a, p, t0, d)
        sec = events(a, p, t0 + p / 2, d)
        if len(e) < 3:
            continue
        odd, oe = stat(e[e[:, 0] % 2 == 1, 2])
        even, ee = stat(e[e[:, 0] % 2 == 0, 2])
        row = dict(
            tic=k,
            seed=r["sectors"],
            period=p,
            t0=t0,
            hours=d * 24,
            count=len(e),
            sectors=len(set(e[:, 1])),
            odd_even_z=(odd - even) / np.hypot(oe, ee),
        )
        for name, x in zip(
            ["depth", "sap", "x_mas", "y_mas", "secondary"], [*e[:, 2:].T, sec[:, 2]]
        ):
            row[name], row[name + "_se"] = stat(x)
        out.append(row)
    return out


def write(name, rows):
    with open(name, "w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    out = survey({r["ticid"]: r for r in csv.DictReader(open("seeds.csv"))})
    write("recomputed.csv", out)
    for r in out:
        print(
            r["tic"],
            r["count"],
            *[
                round(r[n] / r[n + "_se"], 1)
                for n in ["depth", "sap", "x_mas", "y_mas", "secondary"]
            ],
            round(r["odd_even_z"], 1),
        )
