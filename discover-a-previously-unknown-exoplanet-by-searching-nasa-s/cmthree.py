"""Compute finite-mass timing signals near the CM Dra transit trajectories."""

from cmnext import fits, e, p
from cmwindow import source, write
from cmdynamics import np, mu, ratio, ab, inc, pair, ep, pb, trajectory
from cmgeometry import M0, omega, binary_e
from cmclean import mass
from cmshape import statekeys, array
from astropy.constants import R_sun, c, M_sun, M_jup
from pathlib import Path
import ctypes
from functools import lru_cache

masses = [1.0, 3.0, 6.0, 13.0, 30.0]
f = ctypes.CDLL(str(Path("cmthree.so").resolve())).eclipses
vec = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
f.argtypes = [ctypes.c_double] * 5 + [vec, ctypes.c_int, vec, vec]
f.restype = ctypes.c_int
distance = ab * R_sun.value / c.value
jupiter = M_jup.value / (M_sun.value * mass.sum())


def state(t):
    m = M0 + 2 * np.pi * (t - ep) / pb
    E = m
    for _ in range(6):
        E = m + binary_e * np.sin(E)
    freq = (2 * np.pi / pb) / (1 - binary_e * np.cos(E))
    a, b = -np.sin(E) * freq, np.sqrt(1 - binary_e**2) * np.cos(E) * freq
    x, z = pair(t)
    return np.array(
        [
            x,
            0,
            z,
            -np.cos(omega) * a + np.sin(omega) * b,
            0,
            np.sin(omega) * a + np.cos(omega) * b,
        ]
    )


def sample():
    # Require both types plus enough dates to distinguish curvature from a slope.
    data = source("cmstellar.csv")
    out = []
    for s in sorted({int(v["sector"]) for v in data}):
        q = [
            v
            for v in data
            if int(v["sector"]) == s
            and abs((float(v["expected"]) - e + p * 0.5) % p - p * 0.5) > 0.70
        ]
        if len(q) < 15 or min(sum(v["kind"] == k for v in q) for k in ("0", "1")) < 4:
            continue
        out.extend(sorted(q, key=lambda v: float(v["expected"])))
    return out


def predictions(row, data, mj, h=0.004, start_before=0.6):
    q = mj * jupiter
    sectors = np.array([int(v["sector"]) for v in data])
    time = np.array([float(v["expected"]) for v in data])
    starts = np.array(
        [min(time[sectors == s]) - start_before for s in np.unique(sectors)]
    )
    outer = trajectory(starts, array(row, statekeys), 0.025)
    results = []
    for i, s in enumerate(np.unique(sectors)):
        t0 = starts[i]
        t = time[sectors == s] - t0
        init = state(t0)

        def solve(q):
            x = np.r_[init, outer[i] * (1 + q) ** (1 / 3)]
            out = np.empty((len(t), 2))
            assert f(h, mu, ratio[0], q, inc, x, len(t), t, out) == 0
            return out

        zero = solve(0.0)
        actual = solve(q)
        geom = (actual[:, 0] - zero[:, 0]) * 86400
        light = actual[:, 1] * q / (1 + q) * distance
        results.append(np.column_stack((geom, light, geom + light)))
    return np.vstack(results)


def subtract(data, z, order=1):
    # Project out both stellar eclipse offsets and a common trend per sector.
    sectors = np.array([int(r["sector"]) for r in data])
    rel = np.array([int(r["kind"]) for r in data])
    t = np.array([float(r["expected"]) for r in data])
    out = z.copy()
    for s in np.unique(sectors):
        k = sectors == s
        x = (t[k] - t[k].mean()) / 14
        B = np.column_stack([np.ones(len(x)), rel[k], x])
        if order == 2:
            B = np.column_stack([B, x * x])
        if order == 0:
            B = B[:, :2]
        out[k] -= B @ np.linalg.lstsq(B, z[k], rcond=None)[0]
    return out


def run():
    data = sample()
    targets = sorted({v["sector"] for v in data})
    print(len(data), len(targets), jupiter, flush=True)
    out = []
    templates = []
    for name, r in fits():
        for mj in masses:
            y = predictions(r, data, mj)
            z = subtract(data, y)
            record = dict(
                path=name,
                mj=mj,
                count=len(data),
                sectors=len(targets),
                rms_geom=np.std(z[:, 0]),
                rms_light=np.std(z[:, 1]),
                rms_total=np.std(z[:, 2]),
                peak=np.max(abs(z[:, 2])),
            )
            out.append(record)
            if name in ("plane_sap6", "original", "tilt_sap6"):
                y1 = subtract(data, predictions(r, data, mj, h=0.002))
                y2 = subtract(data, predictions(r, data, mj, start_before=4.6))
                record.update(
                    half=np.max(abs(y1[:, 2] - z[:, 2])),
                    early=np.std(y2[:, 2] - z[:, 2]),
                )
                print(
                    name,
                    mj,
                    round(record["rms_total"], 5),
                    round(record["half"], 7),
                    round(record["early"], 6),
                    flush=True,
                )
            else:
                record.update(half="", early="")
            if name == "plane_sap6":
                for v, a, b in zip(data, y, z):
                    templates.append(
                        dict(
                            mj=mj,
                            sector=v["sector"],
                            kind=v["kind"],
                            cycle=v["cycle"],
                            expected=v["expected"],
                            geometry=a[0],
                            flight=a[1],
                            after=b[2],
                        )
                    )
    write("cmthreescales.csv", out)
    write("cmthreetimes.csv", templates)


if __name__ == "__main__":
    run()
