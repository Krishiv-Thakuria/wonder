"""Kepler-271 fixed prediction audit from long cadence pixel photometry."""

import numpy as np
import kepler_fetch as k
from astropy.io import fits
from pathlib import Path

p, e, d = 4.0901766042, 859.327351, 2.625 / 24
known = [
    (10.43547031, 134.82462, 3.4167),
    (7.41084314, 135.75425, 3.245),
    (5.24970432, 135.46911, 2.746),
    (17.4532945, 146.66244, 4.027),
    (21.7203362, 134.7659, 4.252),
]


def download():
    k.base = k.base.replace("0097/009718066", "0082/008280511")
    names = sorted(
        set(
            k.re.findall(
                r"kplr008280511-[0-9]+_lpd-targ.fits.gz",
                k.requests.get(k.base, timeout=30).text,
            )
        )
    )
    if len(names) < 14:
        raise ValueError(names)
    with k.ThreadPoolExecutor(2) as pool:
        list(pool.map(k.get, names))


def read():
    data = []
    for f in sorted(Path(".").glob("kplr008280511-*gz")):
        with fits.open(f) as h:
            a = h[1].data
            q = h[0].header["QUARTER"]
            y, x = np.indices(h[2].data.shape)
            r = np.hypot(x + 1 - h[2].header["CRPIX1"], y + 1 - h[2].header["CRPIX2"])
            mask = (h[2].data & 2) > 0
            t = a["TIME"]
            flux = np.array(
                [
                    a["FLUX"][:, m].sum(axis=1, dtype=float)
                    for m in (mask, mask & (r < 1.35), mask & (r >= 1.35))
                ]
            )
            valid = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(flux).all(axis=0)
            dist = np.min(
                [
                    abs((t - t0 + per / 2) % per - per / 2) * 24 / w
                    for per, t0, w in known
                ],
                axis=0,
            )
            data.append(np.vstack((t, 0 * t + q, dist, flux))[:, valid])
    return np.hstack(data)


def measure(data, scale=1.15, deg=1, offset=0):
    t, q, _, *ys = data[:, data[2] > scale]
    flux = np.array(ys).T
    out = []
    for n in np.unique(np.rint((t - e - offset) / p)):
        mid = e + offset + n * p
        sl = slice(*np.searchsorted(t, [mid - 0.42, mid + 0.42]))
        x = t[sl] - mid
        m = abs(x) < d / 2
        b = abs(x) > 0.093
        if min(sum(x < -0.093), sum(x > 0.093)) < 6 or sum(m) < 4:
            continue
        mat = np.vander(x, deg + 1)
        fit = np.linalg.lstsq(mat[b], flux[sl][b], rcond=None)[0]
        depth = 1e6 * np.mean((mat[m] @ fit - flux[sl][m]), axis=0) / fit[-1]
        out.append([n, q[sl][0], *depth])
    return np.array(out)


def report(a):
    print(
        len(a),
        np.round(a[:, 2:].mean(0), 2),
        np.round(a[:, 2:].std(0, ddof=1) / np.sqrt(len(a)), 2),
        sum(a[:, 2] > 0),
    )


if __name__ == "__main__":
    download()
    data = read()
    a = measure(data)
    np.savetxt(
        "depth4.csv",
        a,
        delimiter=",",
        header="cycle,quarter,aperture_ppm,core_ppm,outer_ppm",
        fmt="%.6f",
    )
    for sub in [
        a,
        a[a[:, 0] % 2 == 0],
        a[a[:, 0] % 2 == 1],
        measure(data, offset=p / 2),
        measure(data, deg=2),
        measure(data, scale=1.7),
    ]:
        report(sub)
    for i in range(4):
        report(a[a[:, 1] % 4 == i])
    controls = [measure(data, offset=u)[:, 2] for u in np.linspace(0.2, p - 0.2, 121)]

    def stat(z):
        return np.mean(z) * np.sqrt(len(z)) / np.std(z, ddof=1)

    print("stat and maximum offset statistic", stat(a[:, 2]), max(map(stat, controls)))
