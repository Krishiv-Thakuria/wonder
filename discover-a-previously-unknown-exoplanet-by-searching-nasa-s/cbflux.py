"""A moving-time coordinate for transits across the primary star of an eclipsing pair."""

from beatfetch import read as read, leg, path, np
from scipy.ndimage import median_filter

dt = 0.02
start = 100
length = 75001
widths = (0.12, 0.20, 0.32, 0.48)


def fold(t, e, p):
    return ((t - e) / p + 0.5) % 1 - 0.5


def clean(v, t, y):
    p = float(v["p"])
    phase = fold(t, float(v["t0"]), p)
    opposite = fold(phase, float(v["sep"]), 1)
    good = (abs(phase) > 0.80 * float(v["pwidth"]) + 0.032 / p) & (
        abs(opposite) > 0.80 * float(v["swidth"]) + 0.032 / p
    )
    if sum(good) < 200:
        return
    # A regular calendar grid prevents the filter joining opposite sides of long interruptions.
    u = np.arange(t[0], t[-1] + dt, dt)
    med = []
    for band in y.T:
        tmp = np.interp(u, t[good], band[good])
        smooth = median_filter(tmp, size=127, mode="nearest")
        med.append(np.interp(t[good], u, smooth))
    y = 1e6 * (y[good] / np.column_stack(med) - 1)
    angle = phase[good] * 2 * np.pi
    X = np.column_stack(
        [np.ones(len(angle))]
        + [fn(h * angle) for h in range(1, 7) for fn in (np.sin, np.cos)]
    )
    keep = np.ones(len(y), bool)
    for _ in range(3):
        c = np.linalg.lstsq(X[keep], y[keep], rcond=None)[0]
        z = y - X @ c
        scale = 1.4826 * np.median(abs(z), axis=0)
        keep = (abs(z) < 4 * scale).all(axis=1)
    return t[good], np.sin(angle), z


def prepare(v, part):
    result = []
    for q in range(18):
        if part != "all" and leg(q) != part:
            continue
        f = path(v["kic"], q)
        if not f.exists():
            continue
        with np.load(f) as h:
            t, y = h["t"], h["y"].T.astype(float)
        if len(t) < 200:
            continue
        item = clean(v, t, y)
        if item is not None:
            result.append((q, *item))
    return result


def amplitude(binary, r, mu):
    return binary / (2 * np.pi) * mu * r ** (1 / 3)


def profile(series, shift, ds=widths):
    # Bin actual samples at the projected coordinate. All branches enter the count.
    data = np.zeros((len(ds), length, 3), dtype="f4")
    for q, t, sine, y in series:
        x = t + shift * sine
        ix = np.floor(((x - start) / dt) + 0.5).astype(int)
        off = min(ix)
        ix -= off
        n = max(ix) + 1
        sums = np.vstack(
            (
                np.zeros(4),
                np.cumsum(
                    np.column_stack(
                        (
                            np.bincount(ix),
                            np.bincount(ix, weights=x - x.min()),
                            np.bincount(ix, weights=y[:, 0]),
                            np.bincount(ix, weights=y[:, 1]),
                        )
                    ),
                    axis=0,
                ),
            )
        )
        for j, d in enumerate(ds):
            half = round(0.5 * d / dt)
            l = round(0.7 * d / dt)
            h = round(1.7 * d / dt)

            def intervals(a, b):
                return sums[h + a : n - h + a] - sums[h + b : n - h + b]

            # Inclusive end points in this symmetric discrete grid.
            left = intervals(1 - l, -h)
            inside = intervals(half + 1, -half)
            right = intervals(1 + h, l)
            good = (
                np.minimum(left[:, 0], right[:, 0])
                >= max(2, int(np.ceil(d / dt * 0.30)))
            ) & (inside[:, 0] >= max(2, int(np.ceil(d / dt * 0.35))))
            if sum(good) < 50:
                continue
            a, b, c = [v[good, 1:] / v[good, :1] for v in (left, inside, right)]
            frac = (b[:, 0] - a[:, 0]) / (c[:, 0] - a[:, 0])
            contrast = a[:, 1:] + frac[:, None] * (c[:, 1:] - a[:, 1:]) - b[:, 1:]
            contrast -= np.median(contrast, axis=0)
            scale = 1.4826 * np.median(abs(contrast), axis=0)
            if min(scale) <= 0:
                continue
            loc = off + h + np.flatnonzero(good)
            sel = (loc >= 0) & (loc < length)
            # Skip coordinates which could be contributed by two quarters.
            conflict = data[j, loc[sel], 2] > 0
            dest = loc[sel]
            data[j, dest, :2] = np.clip(contrast[sel] / scale, -5, 5)
            data[j, dest, 2] = q + 1
            data[j, dest[conflict]] = 0
    return data


def lookup(x, r):
    n = int(np.ceil(1500 / float(r["period"]))) + 1
    i = np.floor(
        float(r["phase"]) + np.arange(n) * (float(r["period"]) * 50) + 0.5
    ).astype(int)
    i = i[i < len(x)]
    i = i[x[i, 2] > 0]
    z = x[i, :2].astype(float) * int(r["sign"])
    q = x[i, 2].astype(int) - 1
    assert len(i) == int(r["n"]) and len(np.unique(q)) == int(r["nq"])
    assert abs(z.sum(0).min() / np.sqrt(len(i)) - float(r["score"])) < 1e-7
    return start + dt * i, q, z
