"""Compare short-cadence shape and duration to the R17 prediction."""

import numpy as np, glob
from astropy.io import fits
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

P, E, W = 3.14586774, 860.241699, 0.866


def read():
    rows = []
    for f in sorted(glob.glob("kplr010130039-*_slc.fits")):
        with fits.open(f) as h:
            a = h[1].data
            t = a["TIME"]
            ok = (a["SAP_QUALITY"] == 0) & np.isfinite(
                t + a["SAP_FLUX"] + a["PDCSAP_FLUX"]
            )
            for p, e, d in [
                (12.75800092, 133.95888, 4.1828),
                (5.47033376, 131.49548, 3.1441),
                (25.0985083, 145.56829, 2.7727),
            ]:
                ok &= abs((t - e + p / 2) % p - p / 2) > 1.1 * d / 24
            rows.append(
                np.column_stack(
                    [t[ok], a["SAP_FLUX"][ok], a["PDCSAP_FLUX"][ok], a["SAP_BKG"][ok]]
                )
            )
    return np.vstack(rows)


def events(a, offset=0):
    t = a[:, 0]
    results = []
    for n in np.unique(np.round((t - E - offset) / P)):
        mid = E + offset + n * P
        sl = slice(*np.searchsorted(t, [mid - 3.5 / 24, mid + 3.5 / 24]))
        u = (t[sl] - mid) * 24
        if min(sum(u < -1.25), sum(u > 1.25), sum(abs(u) < W / 2)) < 30:
            continue
        y = a[sl, 1:]
        mat = np.column_stack([u * 0 + 1, u])
        keep = abs(u) > 1.25
        for _ in range(3):
            beta = np.linalg.lstsq(mat[keep], y[keep], rcond=None)[0]
            resid = (y - mat @ beta) / beta[0] * 1e6
            noise = 1.4826 * np.median(abs(resid[keep]), axis=0)
            keep &= abs(resid[:, 0]) < 5 * noise[0]
        ok = abs(resid[:, 0]) < 5 * noise[0]
        results.append((n, u[ok], resid[ok]))
    return results


def means(q, lo, hi):
    return np.array(
        [
            [n, *-r[(u >= lo) & (u < hi)].mean(0)]
            for n, u, r in q
            if sum((u >= lo) & (u < hi)) >= max(2, (hi - lo) * 25)
        ]
    )


def show(a):
    print(
        len(a),
        np.round(a[:, 1:].mean(0), 2),
        np.round(a[:, 1:].std(0, ddof=1) / np.sqrt(len(a)), 2),
        sum(a[:, 1] > 0),
    )


if __name__ == "__main__":
    data = read()
    print(data.shape, data[0, 0], data[-1, 0])
    q = events(data)
    z = means(q, -W / 2, W / 2)
    np.savetxt(
        "short3.csv",
        z,
        delimiter=",",
        header="cycle,sap_ppm,pdc_ppm,bkg_ppm",
        fmt="%.5f",
    )
    for a in [
        z,
        z[z[:, 0] % 2 == 0],
        z[z[:, 0] % 2 == 1],
        means(events(data, P / 2), -W / 2, W / 2),
    ]:
        show(a)
    for width in [0.4, 0.6, 1, 1.4, 2, 2.6]:
        print(width, end=" ")
        show(means(q, -width / 2, width / 2))
    fig, ax = plt.subplots(figsize=(8, 3.8), layout="constrained")
    for j in np.arange(-3, 3.01, 0.2):
        a = means(q, j - 0.1, j + 0.1)[:, 1]
        ax.errorbar(
            j,
            -a.mean(),
            a.std(ddof=1) / np.sqrt(len(a)),
            fmt="o",
            ms=3,
            color="#1b5072",
        )
    ax.axhline(0, c="gray", lw=0.7)
    ax.axvspan(-W / 2, W / 2, color="#ffb154", alpha=0.25)
    ax.set(
        title="KIC 10130039   /   Kepler short cadence   /   3.14586774 days",
        xlabel="Hours from predicted transit",
        ylabel="Relative aperture flux (ppm)",
    )
    fig.savefig("short3.png", dpi=160)
