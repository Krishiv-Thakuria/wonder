"""Small-planet circular transit fit conditional on the TOI-1438 identification.
Sector bootstrap refits. 2-minute integrations and quadratic limb darkening.
"""

import numpy as np
from scipy.optimize import minimize
from rv1438 import P, E
from measure import write
from astropy.time import Time
from astropy.constants import R_sun, R_earth, GM_sun, au

origin = 400


# Small-planet overlap with locally straight stellar limb, tabulated on a fine grid
def profile(mass, radius, u, v, b2, k):
    ar = (GM_sun.value * mass * (P * 86400 / (2 * np.pi)) ** 2) ** (1 / 3) / (
        radius * R_sun.value
    )
    dt = np.arange(0, 130.01, 0.1)
    x = np.sin(2 * np.pi * dt / (1440 * P))
    z = np.sqrt(b2 + (ar**2 - b2) * x * x)
    h = np.clip((1 - z) / k, -1, 1)
    area = (np.arccos(-h) + h * np.sqrt(1 - h * h)) / np.pi
    mu = np.sqrt(np.maximum(0, 1 - z * z))
    drop = (
        k
        * k
        * 1e6
        * area
        * (1 - u * (1 - mu) - v * (1 - mu) ** 2)
        / (1 - u / 3 - v / 6)
    )
    drop = np.convolve(
        np.r_[drop[10:0:-1], drop, np.zeros(10)],
        np.r_[0.5, np.ones(19), 0.5] / 20,
        "valid",
    )
    duration = P * 24 / np.pi * np.arcsin(np.sqrt(((1 + k) ** 2 - b2) / (ar**2 - b2)))
    return dt, drop, duration, ar


def run(a, rep, col=2):
    t, y, cycle, sector, sigma = (a[:, i] for i in [0, col, 3, 4, 5])
    t = t * 1440
    sector, idx = np.unique(sector, return_inverse=True)
    rng = np.random.default_rng(229650439 + rep)
    mass, radius, temp, u, v = 0.876, 0.820, 5230.0, 0.4, 0.2
    count = np.ones(len(sector))
    if rep:
        count = rng.multinomial(len(sector), count / len(sector))
        mass, radius, temp, u, v = rng.normal(
            [mass, radius, temp, u, v], [0.038, 0.017, 60, 0.05, 0.05]
        )
    weights = count[idx] / sigma**2

    def cost(x):
        center, drift, b2, k = x
        dt, drop, _, _ = profile(mass, radius, u, v, b2, k / 100)
        res = np.interp(abs(t - center - drift * (cycle - origin) / 400), dt, drop)
        return (weights * res * (2 * y + res)).sum()

    sols = []
    for center, b2 in [(0, 0.05), (0, 0.31), (0, 0.60)]:
        res = minimize(
            cost,
            [center, 0, b2, 1.0],
            method="L-BFGS-B",
            bounds=[(-22, 22), (-15, 15), (0, 0.92), (0.27, 1.95)],
            options={"eps": 1.0e-5, "ftol": 1.0e-9},
        )
        sols.append(res)
    best = min(sols, key=lambda q: q.fun)
    if not best.success:
        best = minimize(
            cost,
            best.x,
            method="Nelder-Mead",
            bounds=[(-22, 22), (-15, 15), (0, 0.92), (0.27, 1.95)],
            options=dict(maxiter=1500, xatol=1.0e-5, fatol=1.0e-7),
        )
    center, drift, b2, k = best.x
    dt, drop, duration, ar = profile(mass, radius, u, v, b2, k / 100)
    epoch = E + P * origin + center / 1440
    per = P + drift / 400 / 1440
    return dict(
        rep=rep,
        period=per,
        btjd400=epoch,
        impact=np.sqrt(b2),
        radius_earth=k / 100 * radius * R_sun.value / R_earth.value,
        peak_ppm=drop[0],
        hours=duration,
        a_au=ar * radius * R_sun.value / au.value,
        teq_zero_albedo=temp / np.sqrt(2 * ar),
        delta_chi2=-best.fun,
        btjd1100=epoch + 700 * per,
        success=int(best.success),
    )


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    import sys

    a = np.load("segments1438.npy")
    a = a[abs(a[:, 0]) < 0.098]
    print("raw", run(a, 0, 1), flush=True)
    print("without noisy sector 74", run(a[a[:, 4] != 74], 0), flush=True)
    print("corrected", run(a, 0), flush=True)
    from itertools import repeat

    with ProcessPoolExecutor(2) as pool:
        out = list(pool.map(run, repeat(a), range(int(sys.argv[1]) + 1), chunksize=8))
    write("physical1438.csv", out)
    for k in out[0]:
        print(
            k,
            out[0][k],
            np.percentile([q[k] for q in out[1:]], [2.5, 16, 50, 84, 97.5]),
        )
    print(
        "BJD TDB cycle 1100",
        Time(out[0]["btjd1100"] + 2457000, format="jd", scale="tdb").isot,
    )
