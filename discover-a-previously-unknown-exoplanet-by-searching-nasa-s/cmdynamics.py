"""Numerical orbits around CM Draconis. x and the binary-plane z are in separation units."""

from cmgeometry import (
    np,
    pair,
    ep,
    pb,
    ab,
    pi,
    ratio,
    inc,
    rad,
    re,
    ap,
    e,
    p,
    source,
    write,
    sx,
)
from scipy.optimize import least_squares
from functools import lru_cache
from pathlib import Path
import ctypes, sys, time

t0 = e + 20 * p
mu = (2 * pi / pb) ** 2
fn = ctypes.CDLL(str(Path("cmforce.so").resolve())).arc
d = ctypes.c_double
i = ctypes.c_int
vec = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
fn.argtypes = [d, i, d, d, vec, vec, i, vec, vec]
fn.restype = i


@lru_cache(maxsize=4)
def stars(h):
    lim = int(1500 / h) + 10
    return lim, np.column_stack(pair(t0 + np.arange(-2 * lim, 2 * lim + 1) * h * 0.5))


def trajectory(t, initial, h=0.075):
    lim, tab = stars(h)
    v = np.ascontiguousarray(t - t0, dtype="d")
    out = np.empty((v.size, 6))
    assert (
        fn(
            h,
            lim,
            mu,
            ratio[0],
            tab,
            np.ascontiguousarray(initial, dtype="d"),
            v.size,
            v,
            out,
        )
        == 0
    )
    assert np.isfinite(out).all()
    return out


def init(a, way, pars):
    # Parameterization local to the start point, close to a Kepler orbit.
    # (k,h) are shape coordinates. Quadrupole correction -> not osculating e.
    dt, dp, k, h, iz, ix = pars
    i = iz * rad[0] / ap
    j = ix * rad[0] / ap
    s = 1 - k * k - h * h
    r = a * s / (1 + k)
    v = np.sqrt(mu / a / s)
    vt = v * (1 + k) * np.sqrt(1 + 0.75 * ratio.prod() / a**2)
    vr = v * h
    phase = -dt / 1440 * vt / r
    c, y = np.cos(phase), np.sin(phase)
    R = np.array([way * y, np.sin(i) * c, np.cos(i) * c])
    U = np.array([way * c, -np.sin(i) * y, -np.cos(i) * y])
    V = np.array([0, np.cos(i), -np.sin(i)])
    return np.r_[r * R, vr * R + vt * (U * np.cos(j) + V * np.sin(j))]


def initial(way, pars, h=0.075):
    # Force the average projected angle rate over 28 revolutions to be 2*pi/P
    # to improve optimizer conditioning. Only the returned state is integrated.
    T = 28 * (p + pars[1] / 1440)
    a = (T / (pb * 28)) ** (2 / 3)
    for _ in range(5):
        state = init(a, way, pars)
        end = trajectory(np.array([t0 + T]), state, h)[0]
        angle = np.arctan2(
            end[0] * state[2] - end[2] * state[0], end[2] * state[2] + end[0] * state[0]
        )
        a *= 1 + way * angle / (3 * pi * 28)
    return init(a, way, pars)


def sky(t, initial, h=0.075):
    a = trajectory(t, initial, h)
    return (
        np.stack(
            [
                a[:, 0],
                a[:, 1] * np.sin(inc) + a[:, 2] * np.cos(inc),
                a[:, 2] * np.sin(inc) - a[:, 1] * np.cos(inc),
            ],
            1,
        )
        * ab
    )


def data(key):
    a = [r for r in source("cmtimes.csv") if r["key"] == key]
    return (
        np.array([float(v["obs"]) for v in a]),
        np.array([int(v["star"]) - 1 for v in a]),
        a,
    )


def tc(way, key="sap", h=0.075):
    t, tag, a = data(key)
    k = tag if way == -1 else 1 - tag

    def cost(pars, report=False):
        u = t.copy()
        s = initial(way, pars, h)
        for j in range(3):
            z = trajectory(u, s, h)
            dx = z[:, 0] * ab - sx(u, k)
            v = z[:, 3] * ab - (sx(u + 1.0e-5, k) - sx(u - 1.0e-5, k)) / 2.0e-5
            u -= np.clip(dx / v, -0.12, 0.12)
        if report:
            return s, u
        return (u - t) * 1440

    results = []
    for ecc in [False, True]:

        def aspars(x):
            return np.r_[x, np.zeros(6 - len(x))]

        def obj(x):
            return cost(aspars(x))

        bounds = np.array([120, 5, 0.06, 0.06])[: 4 if ecc else 2]
        start = time.monotonic()
        best = least_squares(
            obj,
            np.zeros(len(bounds)),
            bounds=(-bounds, bounds),
            x_scale=[30, 1, 0.005, 0.005][: len(bounds)],
            loss="soft_l1",
            f_scale=6.0,
            max_nfev=55,
            diff_step=1.0e-4,
        )
        pars = aspars(best.x)
        s, u = cost(pars, True)
        err = (u - t) * 1440
        print(
            key,
            way,
            ecc,
            np.round(pars[:4], 6),
            np.round(
                [
                    np.median(abs(err)),
                    np.sqrt(np.mean(err**2)),
                    best.cost,
                    time.monotonic() - start,
                ],
                3,
            ),
            best.nfev,
            flush=True,
        )
        print(np.round(err, 2), flush=True)
        results.append(
            dict(
                key=key,
                way=way,
                free=int(ecc),
                hstep=h,
                **dict(zip(["dt", "dp", "k", "h", "iz", "ix"], pars)),
                **dict(zip(["x", "y", "z", "vx", "vy", "vz"], s)),
                cost=best.cost,
                mae=np.median(abs(err)),
                rms=np.sqrt(np.mean(err**2)),
            )
        )
    return results


if __name__ == "__main__":
    out = []
    for key in ["sap", "pdc"]:
        for w in [1, -1]:
            out += tc(w, key)
    write("cmdynamics.csv", out)
