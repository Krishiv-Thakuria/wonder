"""One fixed co-orbital clock on both telescopes and its 8,192 reference measurements."""

from collections import defaultdict
from cheopsfetch import file
from cheopsfit import prepare, fit, standard, sample
from cheopstest import unique, shifts, N
from trojanfetch import folder, read, base, np


def segments():
    fields = defaultdict(list)
    for m in read(base / "trojanmasks.csv"):
        fields[m["tic"]].append(m)
    tess = defaultdict(list)
    for v in read(base / "trojantess.csv"):
        tess[v["tic"]].append(v["name"])
    slots = defaultdict(lambda: defaultdict(list))
    for v in read(base / "trojanslots.csv"):
        slots[v["id"]][v["file_key"]].append(v)
    return fields, tess, slots


def phase(t, p, e):
    return (t - e + 0.5 * p) % p - 0.5 * p


def mask(t, masks, ignore=None):
    use = np.ones(len(t), bool)
    for m in masks:
        p = float(m["pl_orbper"])
        e = float(m["pl_tranmid"]) - 2457000
        d = float(m["pl_trandur"]) / 24
        if m["pl_name"] != ignore:
            use &= abs(phase(t, p, e)) > 0.68 * d
        use &= abs(phase(t, p, e + 0.5 * p)) > 0.68 * d
    return use


def here(r):
    return tuple(float(r[k]) for k in ("period", "epoch", "width"))


def adjust(a, r, delta, cols):
    if delta:
        p, e, d = here(r)
        box = abs(phase(a[:, 0], p, e)) < 0.5 * d
        for col in cols:
            a[box, col] *= 1 - delta * 1e-6


def event(r, mission, key, i, t, x, y, z):
    return dict(
        id=r["id"],
        mission=mission,
        file_key=key,
        cycle=int(i),
        mid=t,
        depth1=x,
        depth2=y,
        z1=z[0],
        z2=z[1],
    )


def cheops(r, masks, jobs, delta=0, partial=False):
    p, e, d = here(r)
    values = []
    choices = {}
    for key, slots in jobs.items():
        f = file(dict(file_key=key))
        if partial and not f.exists():
            continue
        with np.load(f) as h:
            a = h["a"]
        adjust(a, r, delta, [1])
        a[~mask(a[:, 0], masks), 4] = 1
        series = prepare(a, dict(masks="1e7,1e6,1"))
        possible = []
        for v in slots:
            u = float(v["mid"])
            local = fit(series, u, d)
            if local is not None:
                possible.append((v, local))
        if not possible:
            continue
        g = sample(series, d)
        if g is None:
            continue
        grid, mu, scale = g
        ix = (shifts(key) * len(grid)).astype(int)
        choices[key] = standard(grid[ix][:, [4, 6]], mu, scale)
        for v, (l, c, h, x, _, y, _) in possible:
            u = float(v["mid"])
            assert abs(phase(u, p, e)) < 1e-8
            z = standard(np.array([x, y]), mu, scale)
            row = event(r, "cheops", key, v["cycle"], u, x, y, z)
            values.append(dict(**row, left=int(l), center=int(c), right=int(h)))
    out = []
    sim = np.zeros((N, 2))
    for v in unique(values):
        sim += choices[v["file_key"]]
        out.append({k: x for k, x in v.items() if k not in ("left", "center", "right")})
    return out, sim / np.sqrt(max(len(out), 1))


def profile(t, y, d):
    if len(t) < 100:
        return
    # Arbitrary integer ticks at two-minute spacing in BTJD.
    start = int(np.rint(t[0] * 720))
    c = np.arange(start, int(np.rint(t[-1] * 720)) + 1) / 720
    yy = (y / np.median(y, axis=0) - 1) * 1e6
    s = np.vstack((np.zeros(3), np.cumsum(np.column_stack((t - t[0], yy)), axis=0)))
    groups = []
    ok = np.ones(len(c), bool)
    for l, h in [(-1.7, -0.7), (-0.5, 0.5), (0.7, 1.7)]:
        a, b = t.searchsorted([c + l * d, c + h * d])
        n = b - a
        ok &= n >= np.ceil(0.6 * d * 720)
        groups.append((s[b] - s[a]) / np.maximum(1, n)[:, None])
    if sum(ok) < 24:
        return
    l, x, h = [v[ok] for v in groups]
    w = (x[:, 0] - l[:, 0]) / (h[:, 0] - l[:, 0])
    depths = l[:, 1:] + w[:, None] * (h[:, 1:] - l[:, 1:]) - x[:, 1:]
    mu = np.median(depths, axis=0)
    scale = np.median(abs(depths - mu), axis=0) * 1.4826
    if min(scale) <= 0:
        return
    series = np.zeros((len(c), 4))
    series[ok, :2] = depths
    series[ok, 2:] = standard(depths, mu, scale)
    return start, ok, series


def tess(r, masks, jobs, delta=0, partial=False, ignore=None):
    p, e, d = here(r)
    out = []
    sim = np.zeros((N + 1, 2))
    counts = np.zeros(N + 1, int)
    for name in jobs:
        f = folder / (name + ".npz")
        if partial and not f.exists():
            continue
        with np.load(f) as h:
            a = h["a"]
        adjust(a, r, delta, [1, 2])
        good = mask(a[:, 0], masks, ignore)
        prof = profile(a[good, 0], a[good, 1:3], d)
        if prof is None:
            continue
        start, ok, y = prof
        low = (start - 0.5) / 720
        first = int(np.floor((low - e) / p)) - 1
        last = int(np.ceil(((start + len(ok)) / 720 - e) / p)) + 1
        offset = np.r_[0, shifts(name)]
        for i in range(first, last + 1):
            t = e + (i + offset) * p
            ix = np.floor(t * 720 + 0.5).astype(int) - start
            rows = np.flatnonzero((ix >= 0) & (ix < len(ok)))
            ixok = ix[rows]
            counts[rows] += ok[ixok]
            sim[rows] += y[ixok, 2:]
            j = ix[0]
            if 0 <= j < len(ok) and ok[j]:
                out.append(
                    event(r, "tess", name, i, (start + j) / 720, *y[j, :2], y[j, 2:])
                )
    assert len(out) == counts[0] == len(set(v["cycle"] for v in out))
    assert np.allclose(sim[0], [sum(v[k] for v in out) for k in ("z1", "z2")])
    return out, sim[1:] / np.sqrt(np.maximum(counts[1:], 1))[:, None]
