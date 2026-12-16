"""Project published CM Draconis trajectories to earlier or later measurements."""

from cmdynamics import np, pair, t0, fn, ratio, mu, inc, ab, rad, re
from cmshape import array, statekeys, occult
from functools import lru_cache


@lru_cache(maxsize=4)
def tabulate(h, lim):
    return np.column_stack(pair(t0 + np.arange(-2 * lim, 2 * lim + 1) * h * 0.5))


def projected(t, row, h=0.05):
    vec = array(row, statekeys)
    ti = np.ascontiguousarray(t - t0, dtype="d")
    lim = max(1, int(np.ceil(max(abs(ti)) / 500.0))) * int(np.ceil(500 / h)) + 10
    grid = tabulate(h, lim)
    out = np.empty((ti.size, 6))
    assert fn(h, lim, mu, ratio[0], grid, vec, len(ti), ti, out) == 0
    x, y, z = out[:, :3].T
    y = y * np.sin(inc) + z * np.cos(inc)
    bx, bz = pair(t)
    return np.array(
        [
            np.hypot(x - f * bx, y - f * np.cos(inc) * bz) * ab / r + 100 * (z < 0)
            for r, f in zip(rad, [-ratio[0], ratio[1]])
        ]
    )


def depth(t, row, h=0.05):
    xy = projected(t, row, h)
    return np.array(
        [
            L * 1e6 * occult(g, float(row["earth"]) * re / r, 0.45, 0.0)
            for g, L, r in zip(xy, [0.545, 0.455], rad)
        ]
    )
