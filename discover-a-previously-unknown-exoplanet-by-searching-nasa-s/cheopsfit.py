"""Two estimates of a CHEOPS transit loss with and without spacecraft roll terms."""

import numpy as np
from k2search import mask


def prepare(a, host):
    if len(a) < 3:
        return
    t, flux, err, scaled, event, angle = a[:, :6].T
    cadence = float(np.median(np.diff(t)))
    assert cadence > 0
    sel = (
        np.isfinite(a[:, [0, 1, 2, 4, 5]]).all(axis=1)
        & (event == 0)
        & (flux > 0)
        & (err > 0)
    )
    sel &= mask(t, host)
    if sel.sum() < 18:
        return
    mid = np.median(flux[sel])
    roll = angle[sel] * np.pi / 180
    design = np.column_stack(
        (
            np.ones(len(roll)),
            np.sin(roll),
            np.cos(roll),
            np.sin(2 * roll),
            np.cos(2 * roll),
        )
    )
    return t[sel], (flux[sel] / mid - 1) * 1e6, err[sel] / mid * 1e6, design, cadence


def fit(series, center, width):
    if series is None:
        return
    t, y, err, W, dt = series
    i, j = np.searchsorted(t, [center - 1.7 * width, center + 1.7 * width])
    if j - i < 18:
        return
    x = (t[i:j] - center) / width
    left = x < -0.7
    inside = abs(x) < 0.5
    right = x >= 0.7
    counts = np.array([left.sum(), inside.sum(), right.sum()])
    if min(counts) < max(6, int(np.ceil(0.15 * width / dt))):
        return
    use = left | inside | right
    A = np.column_stack((-inside[use].astype(float), x[use], W[i:j][use]))
    A /= err[i:j][use, None]
    b = y[i:j][use] / err[i:j][use]
    vals = []
    for dim in (3, 7):
        q = A[:, :dim]
        coeff, _, rank, sing = np.linalg.lstsq(q, b, rcond=1e-9)
        if rank < dim:
            return
        cov = np.linalg.inv(q.T @ q)
        if not cov[0, 0] > 0 or not np.isfinite(cov).all():
            return
        vals.extend((coeff[0], np.sqrt(cov[0, 0])))
    return (*counts, *vals)


def sample(series, width):
    if series is None:
        return
    t = series[0]
    lo = int(np.ceil(t[0] * 720))
    hi = int(np.floor(t[-1] * 720))
    grid = []
    for tick in range(lo, hi + 1):
        row = fit(series, tick / 720, width)
        if row is not None:
            grid.append([tick, *row])
    if len(grid) < 12:
        return
    grid = np.array(grid)
    c = grid[:, [4, 6]]
    loc = np.median(c, axis=0)
    floor = np.median(grid[:, [5, 7]], axis=0)
    scale = np.maximum(floor, np.median(abs(c - loc), axis=0) * 1.4826)
    return grid, loc, scale


def standard(x, loc, scale):
    return np.clip((x - loc) / scale, -5, 5)
