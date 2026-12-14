"""Illustrative coplanar timing perturbations, not fits of masses or eccentricities."""

from astropy.constants import GM_sun, GM_earth
from astropy import units as u
from scipy.integrate import solve_ivp
import numpy as np
from measure import write
from concurrent.futures import ProcessPoolExecutor

mu = (GM_sun.to_value(u.au**3 / u.day**2)) * 1.14
earth = GM_earth.to_value(u.au**3 / u.day**2)
period = np.array([9.99498949, 28.896302])
epoch = np.array([4187.93096 - 280 * period[0], 1398.33255])
cycles = [
    np.array([0, 1, 73, 75, 280, 281, 282, 283, 284, 285, 287, 288]),
    np.array([0, 25, 97, 98, 99]),
]
start = 1385.0


def initial(P, t0, g, e, w):
    # Infer mean anomaly at start given a projected transit on the positive y axis.
    f = np.pi / 2 - w
    E0 = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    M = E0 - e * np.sin(E0) + (start - t0) * 2 * np.pi / P
    E = M
    for _ in range(10):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    a = (g * (P / (2 * np.pi)) ** 2) ** (1 / 3)
    c, s = np.cos(E), np.sin(E)
    rot = np.array([[np.cos(w), -np.sin(w)], [np.sin(w), np.cos(w)]])
    return np.r_[
        rot @ np.array([c - e, np.sqrt(1 - e * e) * s]) * a,
        rot
        @ np.array([-s, np.sqrt(1 - e * e) * c])
        * (2 * np.pi * a / P)
        / (1 - e * c),
    ]


def orbit(m1, m2, e1, e2, w1, w2):
    g1, g2 = earth * m1, earth * m2

    def rhs(t, z):
        x, y, u, v, a, b, c, d = z
        q = (x * x + y * y) ** (-1.5)
        r = (a * a + b * b) ** (-1.5)
        h = ((x - a) ** 2 + (y - b) ** 2) ** (-1.5)
        return [
            u,
            v,
            -(mu + g1) * x * q + g2 * ((a - x) * h - a * r),
            -(mu + g1) * y * q + g2 * ((b - y) * h - b * r),
            c,
            d,
            -(mu + g2) * a * r + g1 * ((x - a) * h - x * q),
            -(mu + g2) * b * r + g1 * ((y - b) * h - y * q),
        ]

    def inside(t, z):
        return z[0]

    def outside(t, z):
        return z[4]

    inside.direction = outside.direction = -1
    P = period.copy()
    refs = epoch.copy()
    for _ in range(3):
        z = np.r_[
            initial(P[0], refs[0], mu + g1, e1, w1),
            initial(P[1], refs[1], mu + g2, e2, w2),
        ]
        sol = solve_ivp(
            rhs,
            (start, 4305.0),
            z,
            method="DOP853",
            rtol=2e-11,
            atol=2e-13,
            events=[inside, outside],
        )
        assert sol.success
        res = []
        for j, (idx, times) in enumerate(zip(cycles, sol.t_events)):
            diff = times[idx] - epoch[j] - idx * period[j]
            trend = np.polyfit(idx, diff, 1)
            P[j] -= trend[0]
            refs[j] -= trend[1]
            res.append((diff - np.polyval(trend, idx)) * 1440)
    return res


def simulate(args):
    m1, m2, e1, e2, w1, w2 = args
    a, b = orbit(*args)
    return dict(
        inner_mass=m1,
        outer_mass=m2,
        e_inner=e1,
        e_outer=e2,
        w_inner=w1,
        w_outer=w2,
        inner_range=np.ptp(a),
        outer_range=np.ptp(b),
        **{f"outer{j}": v for j, v in zip(cycles[1], b)},
    )


if __name__ == "__main__":
    grid = [(0, 0, 0, 0, 0, 0)] + [(m, 10, 0, 0, 0, 0) for m in (3, 10, 30, 100, 300)]
    grid += [
        (m, 10, e, e, w, v)
        for m in (10, 30)
        for e in (0.1, 0.2)
        for w in np.arange(4) * np.pi / 2
        for v in np.arange(4) * np.pi / 2
    ]
    rows = []
    with ProcessPoolExecutor(2) as pool:
        for row in pool.map(simulate, grid):
            rows.append(row)
            print(
                len(rows),
                row["inner_mass"],
                row["e_inner"],
                round(row["inner_range"], 4),
                round(row["outer_range"], 4),
                flush=True,
            )
            write("timing_models.csv", rows)
