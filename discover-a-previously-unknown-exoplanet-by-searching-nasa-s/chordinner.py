"""Compare the allowed impact drift of the shallow TOI-1438 dip to secular torques."""

import csv
import gzip
import sys
from pathlib import Path

from astropy.constants import R_earth, R_sun, au

from model6257 import occult
from rv1438 import E, P
from torque1438 import axes, meta, np, p, speed, write

here = Path(__file__).resolve().parent
ref = 2668.781903926076
b0 = 0.434272801148515
ar = axes(p[0]) * au.value / (0.820 * R_sun.value)
k = 0.8789145286393246 * R_earth.value / (0.820 * R_sun.value)


def read(f):
    with (Path(f) if Path(f).exists() else here / f).open() as h:
        return list(csv.DictReader(h))


def save():
    a = np.load("segments1438.npy")
    a = a[abs(a[:, 0]) < 0.098]
    x, raw, cor, n, sector, s = a.T
    t = E + n * P
    dt = 86400 * (x + t - (ref + (n - 400) * p[0]))
    with gzip.open("chordinner.csv.gz", "wt") as f:
        np.savetxt(
            f,
            np.column_stack([dt, raw, cor, n, sector, s]),
            delimiter=",",
            fmt=["%.7f", "%.5f", "%.5f", "%d", "%d", "%.5f"],
            header="offset_s,raw,corr,n,sector,sigma",
            comments="",
        )


def profile():
    path = Path("chordinner.csv.gz")
    dt, raw, cor, n, sector, s = np.loadtxt(
        path if path.exists() else here / path.name, skiprows=1, delimiter=","
    ).T
    z = np.arange(0.00001, 1.1, 0.00001)
    f = occult(z, k, 0.4, 0.2) * 1e6
    yrs = (n - 400) * p[0] / 365.25
    a = np.sin(2 * np.pi * (dt[:, None] + np.arange(-50, 51, 20)) / (86400 * p[0])) ** 2
    rows = []
    for rate in np.arange(-60, 61) * 0.002:
        b = b0 + rate * yrs
        d = np.sqrt(b[:, None] ** 2 * (1 - a) + ar**2 * a)
        m = np.interp(d, z, f).mean(1)
        h = np.sum((m / s) ** 2)
        row = dict(rate=rate, n=len(np.unique(n)), windows=len(dt))
        for key, y in [("raw", raw), ("corrected", cor)]:
            g = -np.sum(y * m / s**2)
            row[key + "_fixed"] = h - 2 * g
            row[key + "_amp"] = g / h
            row[key + "_scaled"] = -(max(0.0, g) ** 2) / h
        rows.append(row)
    write("innerprofile.csv", rows)
    for key in ["corrected_fixed", "corrected_scaled", "raw_fixed", "raw_scaled"]:
        best = min(rows, key=lambda r: r[key])
        print(key, best["rate"], rows[60][key] - best[key], flush=True)
    return rows


def evaluate(ip):
    # The relative inclinations are restricted to <=12 degrees for this
    # illustration. At modest inclinations circular secular theory is useful.
    profile = read("torqueprofile.csv")
    arvec = np.array([ar, meta[1][1], meta[2][1]])
    impact = np.array([b0, meta[1][2], meta[2][2]])
    axes3 = axes(p)
    out = []
    for masses_bc, mb, mc in [
        ("nominal", 9.4, 10.6),
        ("shifted", 9.4 * 1.2, 10.6 * 0.8),
    ]:
        for mass in (0.0, 0.5, 1.0, 2.0):
            for opposite in (0, 1):
                for inner_sign in (-1, 1):
                    side = np.array([inner_sign, 1, 1 - 2 * opposite])
                    cosi = side * impact / arvec
                    sini = np.sqrt(1 - cosi * cosi)
                    # finer grid between b & c, whose torque is stronger.
                    dv, dc = np.meshgrid(
                        np.arange(-12, 12.01, 0.1), np.arange(-6, 6.001, 0.025)
                    )
                    angles = np.radians([dv, dv * 0, dc])
                    ok = dv * 0 == 0
                    rates = np.zeros_like(angles)
                    m = np.array([mass, mb, mc])
                    i_max = np.zeros_like(dv)
                    for i, j in [(0, 1), (0, 2), (1, 2)]:
                        dom = angles[j] - angles[i]
                        c = cosi[i] * cosi[j] + sini[i] * sini[j] * np.cos(dom)
                        h = sini[i] * sini[j] * np.sin(dom)
                        ok &= c >= np.cos(np.deg2rad(12))
                        i_max = np.maximum(i_max, np.rad2deg(np.arccos(c)))
                        # The same interaction enters the other orbit with opposite sign.
                        w = speed(i, p[j], 1.0, c, h)
                        rates[i] += m[j] * w
                        rates[j] -= m[i] * w * np.sqrt(axes3[i] / axes3[j])
                    assert (
                        np.max(abs(np.einsum("i,ijk->jk", m * np.sqrt(axes3), rates)))
                        < 1e-13
                    )
                    delta = np.zeros_like(dv)
                    slopes = rates * (arvec * side)[:, None, None]
                    for j, key in [(1, "b"), (2, "c")]:
                        table = [r for r in profile if r["body"] == key]
                        cost = np.array([float(r["cost"]) for r in table])
                        delta += np.interp(
                            slopes[j],
                            [float(r["rate"]) for r in table],
                            cost - cost[30],
                            left=np.inf,
                            right=np.inf,
                        )
                    for obs in ["corrected_fixed", "corrected_scaled", "raw_scaled"]:
                        grid = [r["rate"] for r in ip]
                        cost = [r[obs] - ip[60][obs] for r in ip]
                        inner = np.interp(
                            slopes[0], grid, cost, left=np.inf, right=np.inf
                        )
                        joint = np.where(ok, delta + inner, np.inf)
                        q = np.unravel_index(np.argmin(joint), dv.shape)
                        out.append(
                            dict(
                                pair=masses_bc,
                                mass=mass,
                                opposite=opposite,
                                inner_side=inner_sign,
                                observable=obs,
                                improvement=-joint[q],
                                known_gain=-delta[q],
                                inner_gain=-inner[q],
                                node0=dv[q],
                                node_c=dc[q],
                                maxI=i_max[q],
                                dot_inner=slopes[0][q],
                                dot_b=slopes[1][q],
                                dot_c=slopes[2][q],
                                maxrate=np.max(abs(slopes[0][ok])),
                            )
                        )
            z = [
                r
                for r in out
                if r["pair"] == masses_bc
                and r["mass"] == mass
                and r["observable"] == "corrected_scaled"
            ]
            print(masses_bc, mass, max(z, key=lambda r: r["improvement"]), flush=True)
            write("threechord.csv", out)


if __name__ == "__main__":
    if "--save" in sys.argv:
        save()
    evaluate(profile())
