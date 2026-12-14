"""Conditional eclipse timescales for a small companion star. No orbital prior or binary probability."""

from model6257 import segments, fit, binned, GM_sun, R_sun, np, grid, p, write
from scipy.optimize import brentq
from pathlib import Path
import csv

# A single-star mass estimate and inverse empirical M-R relation. See TOI6257.md.
star = 0.22
rad = (star + 0.024) / 1.055


def separation(mass=star, radius=rad, secondary=0.0):
    return (GM_sun.value * (mass + secondary) * (p * 86400 / (2 * np.pi)) ** 2) ** (
        1 / 3
    ) / (radius * R_sun.value)


def central(ar, k, ecc):
    alpha = np.arcsin((1 + k) / (ar * np.sqrt(1 - ecc * ecc)))
    return (alpha + ecc * np.sin(alpha)) * p * 24 / np.pi


def position(ar, ecc):
    # Eccentric anomaly relative to apastron. Observer along the orbit's major axis.
    phase = 2 * np.pi * grid / (p * 24)
    u = phase.copy()
    for i in range(6):
        u -= (u + ecc * np.sin(u) - phase) / (1 + ecc * np.cos(u))
    sky2 = (ar * np.sin(u)) ** 2 * (1 - ecc**2)
    along2 = ((np.cos(u) + ecc) / (1 + ecc)) ** 2
    return lambda impact: np.sqrt(sky2 + impact**2 * along2)


if __name__ == "__main__":
    reference = list(csv.DictReader(Path(__file__).with_name("model6257.csv").open()))
    target, neighbor = reference[:2]
    k = float(neighbor["k"])
    for r, m in [(rad, 0.0), (rad, 0.08), (0.28, 0.0)]:
        ar = separation(radius=r, secondary=m)
        print(
            r,
            m,
            central(ar, k, 0.0),
            *[
                brentq(lambda x: central(ar, k, x) - float(ref["duration"]), 0, 0.9)
                for ref in [target, neighbor]
            ],
            flush=True,
        )
    a = segments("spoc") + segments("qlp")
    out = []
    for col in [0, 1]:
        data = binned(a, col)
        for radius, m in [(rad, 0.0), (rad, 0.08), (0.28, 0.0)]:
            ar = separation(radius=radius, secondary=m)
            for ec in [0.0, 0.2, 0.4, 0.6, 0.7, 0.75, 0.8, 0.82, 0.85, 0.88]:
                f = position(ar, ec)
                assert (
                    abs(central(ar, k, ec) - 2 * np.interp(1 + k, f(0), grid)) < 0.001
                )
                r = fit(data, "neighbor", 0, col, "combined", f)
                assert ar * (1 - ec) > 1 + r["k"]
                out.append(dict(**r, star_radius=radius, mass_added=m, ecc=ec))
                if m == 0 and radius == rad:
                    print(
                        col,
                        ec,
                        *[round(r[x], 3) for x in ["duration", "k", "impact", "score"]],
                        flush=True,
                    )
    write("duration6257.csv", out)
