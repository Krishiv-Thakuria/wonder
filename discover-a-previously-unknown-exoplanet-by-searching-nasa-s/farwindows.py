"""Independent local Kepler contrasts for longer-period transits."""

from sunrise import np, mask, readcurve, exposure, read, write, base, mad, Path
from dawnload import source
from collections import defaultdict

sizes = np.array([7, 11, 15, 21, 29, 39])
step = 2 * exposure


def group_data(b, held=False):
    files = defaultdict(list)
    mode = "check" if held else "train"
    for v in source(f"dawn{b:02}_{mode}.csv"):
        files[v["kic"]].append(v)
    result = []
    masks = source("dawnmasks.csv")
    for v in source(f"dawn{b:02}_fields.csv"):
        k = v["kic"]
        assert len(files[k]) == int(v[mode])
        result.append(
            (
                k,
                sorted(files[k], key=lambda r: int(r["q"])),
                [r for r in masks if r["kic"] == k],
            )
        )
    return result


def raw(v, masks):
    t, y = readcurve(v)
    if len(t) < 200:
        return
    ok = mask(t, masks)
    if ok.sum() < 150:
        return
    y = 1.0e6 * (y / np.median(y[ok], axis=0) - 1.0)
    j = np.rint((t - t[0]) / exposure).astype(int)
    assert np.all(np.diff(j) > 0)
    # Mask isolated large spikes of either sign. Require adjacent observations.
    diff = np.diff(y, axis=0)
    sc = mad(diff[np.diff(j) == 1], scale="normal", axis=0)
    spike = (
        (abs(diff[1:]) > 7 * sc)
        & (abs(diff[:-1]) > 7 * sc)
        & (diff[1:] * diff[:-1] < 0)
    )
    ok[1:-1] &= ~(spike.any(1) & (j[2:] - j[:-2] == 2))
    x = j[ok].astype(float)
    g = np.zeros((j[-1] + 1, 4))
    g[j[ok]] = np.column_stack([np.ones(len(x)), x, y[ok]])
    cum = np.vstack([np.zeros((1, 4)), np.cumsum(g, axis=0)])
    return t[0], cum


def window(acc, w):
    j = np.arange(len(acc) - 1)

    def part(l, r):
        return (
            acc[np.minimum(len(j), np.maximum(0, j + r + 1))]
            - acc[np.minimum(len(j), np.maximum(0, j + l))]
        )

    outer = int(round(1.75 * w))
    inner = int(round(0.75 * w))
    left, core, right = (
        part(-outer, -inner),
        part(-(w // 2), w // 2),
        part(inner, outer),
    )
    ok = (left[:, 0] >= 0.60 * w) & (right[:, 0] >= 0.60 * w) & (core[:, 0] >= 0.72 * w)
    # Require some data within ~one long exposure of the center.
    ok &= part(-1, 1)[:, 0] >= 1
    out = np.zeros((len(j), 4))
    if sum(ok) < 100:
        return out
    a, c, b = [v[ok, 1:] / v[ok, 0, None] for v in (left, core, right)]
    wgt = (c[:, 0] - a[:, 0]) / (b[:, 0] - a[:, 0])
    d = a[:, 1:] + wgt[:, None] * (b[:, 1:] - a[:, 1:]) - c[:, 1:]
    mid = np.median(d, axis=0)
    scale = mad(d, axis=0, scale="normal")
    if not np.isfinite(scale).all() or min(scale) <= 0:
        return out
    out[ok] = np.column_stack([np.clip((d - mid) / scale, -7, 7), d])
    return out


def bank(files, masks, ws=sizes):
    out = {}
    for v in files:
        u = raw(v, masks)
        if not u:
            continue
        a, g = u
        out[int(v["q"])] = (a, {w: window(g, w) for w in ws})
    return out


def grid(rho, span):
    # Divide by expected duration. Two Kepler exposures per search cell.
    boundaries = ((sizes[1:] + sizes[:-1]) * exposure / (2 * 0.060)) ** 3 * rho / 1.408
    out = []
    for w, l, h in zip(sizes, np.r_[0, boundaries], np.r_[boundaries, 351.0]):
        lo = max(48.0, l)
        hi = min(350.0, h)
        if lo >= hi:
            continue
        periods = np.exp(np.arange(np.log(lo), np.log(hi), 0.34 * w * exposure / span))
        out.append((w, periods))
    return out


def at(d, q, days, w):
    a, z = d[q]
    r = z[w]
    j = np.rint((days - a) / exposure).astype(int)
    a = r[j.clip(0, len(r) - 1)]
    a[(j < 0) | (j >= len(r))] = 0
    return a


def events(d, p, e, w):
    out = []
    for q, (t, z) in d.items():
        pos = t + ((e - t) % p)
        last = t + (len(z[w]) - 0.5) * exposure
        days = np.arange(pos, last, p)
        if not len(days):
            continue
        vals = at(d, q, days, w)
        out.extend((q, a, b) for a, b in zip(days, vals) if b[:2].any())
    return out


def score(a, sign):
    # Return the weaker reduction, capped when one crossing dominates.
    n = a.shape[0]
    v = sign * a[:, :2]
    full = v.sum(0) / np.sqrt(n)
    weak = (v.sum(0) - v.max(0)) / np.sqrt(max(1, n - 1))
    return np.minimum(full.min(0), weak.min(0) + 1.5)
