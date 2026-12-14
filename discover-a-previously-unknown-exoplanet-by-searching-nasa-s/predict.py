"""Conditional event bootstrap and geocentric UTC forecasts for two leads."""

import numpy as np
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.constants import c
import astropy.units as units
from follow import chunks, shape, load, write
from cleanfit import mask
from hipcheck import P, E, D
from astropy.utils import iers

iers.conf.auto_download = False


def bootstrap(q, width, draws=500):
    # Profile out a shared depth for each trial. Sample entire events in early/late strata.
    x, y, err, n, sector = q.T
    cycles, idx = np.unique(n, return_inverse=True)
    early = np.unique(idx[sector < 98])
    late = np.unique(idx[sector >= 98])
    rng = np.random.default_rng(4288)

    def fit(counts):
        w = np.sqrt(counts[idx]) / err

        def f(v):
            t0, dp, scale, fraction = v
            z = shape(x - t0 - n * dp / 1000, scale, fraction)
            dep = -np.sum(w * w * y * z) / max(np.sum((w * z) ** 2), 1e-9)
            return (y + dep * z) * w

        res = least_squares(
            f,
            [0, 0, width, 0.14],
            bounds=(
                [-0.07, -0.35, 0.5 * width, 0.025],
                [0.07, 0.35, 1.55 * width, 0.49],
            ),
            max_nfev=60,
        )
        return res.x

    center = fit(np.ones(len(cycles)))
    result = []
    for _ in range(draws):
        ids = np.concatenate([rng.choice(g, size=len(g)) for g in [early, late]])
        result.append(fit(np.bincount(ids, minlength=len(cycles))))
    return center, np.asarray(result)


def utc(jd, ra, dec):
    star = SkyCoord(ra * units.deg, dec * units.deg)
    v = star.cartesian.xyz.value
    b = Time(jd, format="jd", scale="tdb")
    geo = b
    for _ in range(3):
        earth = get_body_barycentric("earth", geo).xyz
        dt = (np.sum(earth * v) / c).to(units.s)
        geo = b - dt
    return geo.utc.isot[:19]


def run(k, p, e, width, ra, dec):
    a = load(k)
    if k == "146282666":
        a = a[mask(a[:, 0]) & (abs(a[:, 0] - e - 10 * p) > 1)]
    print(k, flush=True)
    forecasts = []
    for deg, col in [(1, 2), (2, 2), (1, 3)]:
        q = chunks(a, p, e, col=col, deg=deg, half=0.44)
        if k == "447536804":
            # Require direct coverage of central transit. Cycle 4 falls in a gap.
            q = q[np.isin(q[:, 3], np.unique(q[abs(q[:, 0]) < width * 0.35, 3]))]
        print("events", len(np.unique(q[:, 3])), flush=True)
        center, samples = bootstrap(q, width, 500 if deg == 1 and col == 2 else 100)
        print(
            deg,
            col,
            center,
            "period",
            p + center[1] / 1000,
            "offset min percentiles at +30",
            np.percentile(
                (samples[:, 0] + 30 * samples[:, 1] / 1000) * 1440, [2.5, 50, 97.5]
            ),
            flush=True,
        )
        forecasts.append((center, samples))
    center, samples = forecasts[0]
    out = []
    for n in range(100):
        bjd = 2457000 + e + n * p
        m = bjd + center[0] + n * center[1] / 1000
        if not 2461389 <= m < 2461570:
            continue
        mids = samples[:, 0] + n * samples[:, 1] / 1000
        qlo, qhi = np.percentile((mids + bjd - m) * 1440, [2.5, 97.5])
        offsets = [(v[0] + n * v[1] / 1000 + bjd - m) * 1440 for v, _ in forecasts[1:]]
        out.append(
            dict(
                cycle=n,
                bjd_tdb=round(m, 6),
                utc_geocenter=utc(m, ra, dec),
                low_min=round(qlo, 1),
                high_min=round(qhi, 1),
                quadratic_offset_min=round(offsets[0], 1),
                sap_offset_min=round(offsets[1], 1),
            )
        )
    write(k + "-times.csv", out)


if __name__ == "__main__":
    run("146282666", 9.99498949, 4187.93096, 0.23076, 35.98817, -34.10995)
    run("447536804", P, E, D, 253.376837, -63.235108)
