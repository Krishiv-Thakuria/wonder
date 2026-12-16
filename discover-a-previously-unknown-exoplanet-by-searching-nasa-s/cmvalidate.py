"""Check the CM Draconis numerical model and save its crossing predictions."""

from cmshape import (
    np,
    param,
    array,
    statekeys,
    short,
    loss,
    objective,
    source,
    write,
    physical,
    losses,
    pair,
    trajectory,
    rad,
    re,
    ab,
    t0,
    e,
    p,
)
from cmdynamics import mu, ratio, inc
from cmgeometry import binary_e, omega, M0, pb
from scipy.integrate import solve_ivp
from astropy.constants import R_sun, au, L_sun, sigma_sb
import math, sys


def double(t, v):
    # Independently solve Kepler's equation with Newton iterations, then
    # sum point accelerations directly. Work in binary separation units.
    mean = M0 + (t - t0 + (t0 - 1738.66065)) * (2 * math.pi / pb)
    E = mean
    for j in range(3):
        E -= (E - binary_e * math.sin(E) - mean) / (1 - binary_e * math.cos(E))
    nu = math.atan2(math.sqrt(1 - binary_e**2) * math.sin(E), math.cos(E) - binary_e)
    r = 1 - binary_e * math.cos(E)
    bx = -r * math.cos(nu + omega)
    bz = r * math.sin(nu + omega)
    x, y, z, dx, dy, dz = v
    f = g = h = 0.0
    for m, fac in [(ratio[1], -ratio[0]), (ratio[0], ratio[1])]:
        rx = fac * bx - x
        rz = fac * bz - z
        a = mu * m / (rx * rx + y * y + rz * rz) ** 1.5
        f += a * rx
        g -= a * y
        h += a * rz
    return dx, dy, dz, f, g, h


def check(state):
    dev = 0.0
    small = 0.0
    for end in [1690.0, 3700.0]:
        grid = np.linspace(t0, end, 3001)
        sol = solve_ivp(
            double,
            (t0, end),
            state,
            rtol=1.0e-11,
            atol=1.0e-13,
            method="DOP853",
            t_eval=grid,
            max_step=0.24,
        )
        assert sol.success
        for j, dt in enumerate([0.075, 0.025]):
            xyz = trajectory(grid, state, dt)[:, :3]
            error = (
                np.linalg.norm(xyz - sol.y[:3].T, axis=1).max()
                * ab
                * R_sun.value
                / 1000
            )
            if j:
                small = max(small, error)
            else:
                dev = max(dev, error)
    return dev, small


def periods(state):
    u = e + p * np.arange(-21, 49)
    for j in range(5):
        xyz = trajectory(u, state)
        u -= xyz[:, 0] / xyz[:, 3]
    assert np.all(xyz[:, 2] > 0)
    dur = np.diff(u)
    return dur.mean(), dur.min(), dur.max()


def radiation(state):
    t = np.arange(1732, 3660, 0.105)
    xyz = trajectory(t, state)[:, :3]
    x, z = pair(t)
    coord = np.column_stack((x, np.zeros(len(t)), z))
    rate = np.zeros(len(t))
    for L, c in [(0.006, -ratio[0]), (0.005, ratio[1])]:
        dist = np.linalg.norm(xyz - c * coord, axis=1) * ab * R_sun.value / au.value
        rate += L / dist**2
    flux = L_sun.value * rate.mean() / (4 * np.pi * au.value**2)
    teq = (flux / (4 * sigma_sb.value)) ** 0.25
    dist = np.linalg.norm(xyz, axis=1).mean() * ab * R_sun.value / au.value
    return dist, rate.mean(), teq, teq * 0.7**0.25


def predict(row, n):
    state = array(row, statekeys)
    t = e + n * p + np.arange(-930, 931) / 1440
    radius = float(row["earth"])
    light = losses(t, state, radius)
    gap = physical(t, state)
    sep = abs((t - 1738.66065 + pb * 0.25) % (pb * 0.5) - pb * 0.25)
    for k in [0, 1]:
        j = np.where(light[k] > 0.1)[0]
        for g in np.split(j, np.where(np.diff(j) > 1)[0] + 1):
            if not len(g):
                continue
            kept = g[sep[g] > 0.047]
            yield dict(
                key=row["key"],
                way=row["way"],
                cycle=n,
                star=k + 1,
                first=t[g[0]],
                last=t[g[-1]],
                peak=t[g[np.argmax(light[k, g])]],
                minutes=len(g),
                quiet=len(kept),
                impact=gap[k, g].min(),
                loss=light[k, g].max(),
                max_clean=light[k, kept].max() if len(kept) else 0.0,
            )


def run(verify):
    out = []
    future = []
    for row in source("cmshape.csv"):
        key = row["key"]
        way = int(row["way"])
        vec = array(row, statekeys)
        high, low = check(vec) if verify else (None, None)
        per, l, h = periods(vec)
        d, f, t, albedo = radiation(vec)
        data = short(key)
        obj, model, base = objective(data, way, sub=9)
        g = (loss(base) - loss(obj(array(row, param)))).sum()
        rec = dict(
            key=key,
            way=way,
            radius=row["earth"],
            period=per,
            pmin=l,
            pmax=h,
            dist_au=d,
            insolation=f,
            temp0=t,
            temp3=albedo,
            error_km=high,
            fine_km=low,
            score=row["gain"],
            score9=g,
        )
        out.append(rec)
        print(key, way, np.round([per, d, f, t, albedo, g], 6), high, low, flush=True)
        for n in [-21, -13, -12, -11, 19]:
            future.extend(predict(row, n))
    if verify:
        write("cmvalidate.csv", out)
        write("cmforecast.csv", future)


if __name__ == "__main__":
    run(True)
