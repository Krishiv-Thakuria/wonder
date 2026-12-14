"""Remove the revised long period ephemeris, evaluate short events and compare phases."""

from follow import *
from localize import P, T
from scipy.stats import median_abs_deviation
import math


def mask(t):
    return abs((t - 1398.33255 + 28.896302 / 2) % 28.896302 - 28.896302 / 2) > 0.37


def slide(a, d=0.22768, frac=0.12057):
    # Uniform sampling at two minutes. Prefix sums estimate a local symmetric dip.
    t, y = a[:, 0], a[:, 2]
    ix = np.argsort(t)
    t = t[ix]
    y = y[ix]
    wx = np.arange(-4.99, 4.99, 0.002)
    cycles = np.unique(np.rint((t - T) / P))
    mid = T + cycles[:, None] * P + wx
    total = np.zeros_like(mid)
    sums = np.r_[0.0, np.cumsum(y)]

    def mean(l, r):
        il, ir = [np.searchsorted(t, mid + dt) for dt in (l, r)]
        ok = (ir - il) > 0.65 * (r - l) * 720
        return np.where(ok, (sums[ir] - sums[il]) / np.maximum(ir - il, 1), np.nan)

    dep = (mean(-0.32, -0.15) + mean(0.15, 0.32)) / 2 - mean(-0.084, 0.084)
    count = np.isfinite(dep).sum(axis=0)
    v = np.nansum(dep, axis=0) / np.sqrt(np.maximum(1, count))
    i = np.argmin(abs(wx))
    other = (abs(wx) > 0.5) & (count >= max(5, count[i] - 3))
    print(
        "Phase control:",
        count[i],
        "events, center",
        round(v[i] / np.sqrt(count[i]), 1),
        "ppm, largest other score relative to center",
        round(max(v[other]) / v[i], 3),
        "larger",
        sum(v[other] >= v[i]),
        "of",
        sum(other),
    )
    return wx, v, count


def summarize():
    a = load("146282666")
    # Eliminate the entire overlap by cutting the final short-period window.
    a = a[mask(a[:, 0]) & (abs(a[:, 0] - T - 10 * P) > 1)]
    q = chunks(a, P, T)
    ep, per, d, frac, dep = fit(q, P, T)
    keep = chunks(a, per, ep)
    out = amplitudes(keep, d, frac)
    write("clean.csv", out)
    for k in [2, 3]:
        for deg in [1, 2]:
            parts = chunks(a, per, ep, col=k, deg=deg)
            amps = amplitudes(parts, d, frac)
            summary(f"flux {k} degree {deg}", [r["ppm"] for r in amps])
            summary(
                "half",
                [
                    r["ppm"]
                    for r in amplitudes(
                        chunks(a, per, ep + per / 2, col=k, deg=deg), d, frac
                    )
                ],
            )
    for k in (0, 1):
        summary(f"parity {k}", [r["ppm"] for r in out if r["cycle"] % 2 == k])
    for subset in [a, a[a[:, 1] > 100]]:
        slide(subset)
    # Nominal TIC radius and temperature from SPOC. log(g) in cgs.
    R = 1.22059
    Teff = 6090
    g = 10**4.3218298 / 100
    rs = R * 6.957e8
    sma = (g * rs**2 * (per * 86400 / (2 * math.pi)) ** 2) ** (1 / 3)
    print(
        "Rp Earth radii, a au, Teq zero albedo K, max circular duration hours:",
        R * 109.1 * np.sqrt(dep * 1e-6),
        sma / 149597870700,
        Teff * np.sqrt(rs / (2 * sma)),
        24 * per / np.pi * np.arcsin((1 + np.sqrt(dep * 1e-6)) * rs / sma),
    )
    plot(a, ep, per, d, frac, dep, "clean-fold.png")


if __name__ == "__main__":
    summarize()
