"""Local brightness contrasts on a grid, in the two Kepler flux products."""

import numpy as np
from beatlist import read
from beatfetch import path, leg

durations = (0.08, 0.14, 0.22, 0.34, 0.50)
start = 100.0
step = 0.01
centers = np.arange(150001) * step + start
modulations = (0.0, 0.5, 1.5)


def known(kic):
    b = next(r for r in read("beatphases.csv") if r["kic"] == kic)
    masks = []
    for v in read("beatmasks.csv"):
        if v["kic"] != kic:
            continue
        if v["name"] == b["anchor"]:
            masks.append(tuple(float(b[k]) for k in ("mean_p", "expected", "half")))
        else:
            masks.append(tuple(float(v[k]) for k in ("p", "t", "half")))
    return float(b["cycle"]), float(b["phase"]), masks


def contrast(t, y, u, d):
    # Interpolate between the means of the two shoulders, evaluated at
    # the mean time inside the trial transit. This cancels a linear ramp.
    data = np.column_stack((t - t[0], y))
    sums = np.vstack((np.zeros(3), np.cumsum(data, axis=0)))
    ok = np.ones(len(u), bool)
    groups = []
    for lo, hi in ((-1.7, -0.7), (-0.5, 0.5), (0.7, 1.7)):
        a, b = t.searchsorted([u + lo * d, u + hi * d])
        n = b - a
        ok &= n >= max(3, int(np.ceil(0.65 * d / 0.020434)))
        groups.append((sums[b] - sums[a]) / np.maximum(1, n[:, None]))
    l, m, r = [v[ok] for v in groups]
    w = (m[:, 0] - l[:, 0]) / (r[:, 0] - l[:, 0])
    return ok, l[:, 1:] + w[:, None] * (r[:, 1:] - l[:, 1:]) - m[:, 1:]


def profiles(kic, part, noise_ppm=0.0, realization=0, *, masks_only=None):
    cycle, phase, masks = known(kic) if masks_only is None else (10.0, 0.0, masks_only)
    out = np.zeros((len(durations), len(centers), 3), dtype="f4")
    for q in range(18):
        if leg(q) != part:
            continue
        if not path(kic, q).exists():
            continue
        with np.load(path(kic, q)) as f:
            t, y = f["t"], f["y"].T.astype(float)
        if len(t) < 120:
            continue
        keep = np.ones(len(t), bool)
        for p, e, half in masks:
            keep &= abs((t - e + p / 2) % p - p / 2) > half
        t, y = t[keep], y[keep]
        if len(t) < 120:
            continue
        y = (y / np.median(y, axis=0) - 1) * 1e6
        if noise_ppm:
            rng = np.random.default_rng([31903, int(kic), q, realization])
            y += rng.normal(0, noise_ppm, (len(t), 1))
        idx = np.arange(*centers.searchsorted([t[0], t[-1]]))
        for a, d in enumerate(durations):
            ok, val = contrast(t, y, centers[idx], d)
            if len(val) < 100:
                continue
            val -= np.median(val, axis=0)
            sig = np.median(abs(val), axis=0) * 1.4826
            if min(sig) <= 0:
                continue
            loc = idx[ok]
            out[a, loc, :2] = np.clip(val / sig, -5, 5)
            out[a, loc, 2] = q + 1
    assert np.isfinite(out).all()
    return out, cycle, phase


def mapped(d, mode, cycle, phase):
    # Three trial delay templates, including a strictly periodic one.
    t = centers - mode * d * np.sin((centers - 800) * (2 * np.pi / cycle) + phase)
    return np.rint((t - start) / step).astype(int).clip(0, len(t) - 1)


def extract(prof, b, r, cycle, phase):
    d = durations[b]
    p, e, mode = map(float, (r["period"], r["epoch"], r["mode"]))
    it = mapped(d, mode, cycle, phase)
    n = int(np.ceil((centers[-1] - e) / p)) + 1
    ix = np.floor((e - start + p * np.arange(n)) / step + 0.5).astype(int)
    ix = ix[(ix >= 0) & (ix < len(it))]
    z = it[ix]
    z = z[prof[b, z, 2] > 0]
    vals = prof[b, z, :2].astype(float) * int(r["sign"])
    return centers[z], prof[b, z, 2].astype(int) - 1, vals
