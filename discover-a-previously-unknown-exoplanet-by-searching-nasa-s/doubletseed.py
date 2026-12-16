"""Infer transverse speed from two crossings, then connect different conjunctions."""

from doubletclean import fetch, prepare, pos, np, systems, read, write, Path, mad
import sys
from scipy.signal import find_peaks

tau = 2 * np.pi
minutes = 1440.0


def clocks():
    return {
        r["tic"]: {k: (v if k == "tic" else float(v)) for k, v in r.items()}
        for r in read(Path("doubletstars.csv"))
    }


def extrema(data, sign):
    s, t, y, sd = data
    cadence = np.percentile(np.diff(t), 15)
    c = np.cumsum(np.vstack([np.zeros(2), np.clip(-sign * y / sd, -4, 4)]), axis=0)
    found = []
    for m in (16, 26, 42, 66, 100, 154, 230):
        w = m / minutes
        if w < 2.05 * cadence:
            continue
        lo, hi = np.searchsorted(t, np.array([t - w / 2, t + w / 2]))
        n = hi - lo
        ok = (n >= 3) & (n > 0.7 * w / cadence)
        if ok.sum() < 80:
            continue
        h = (c[hi] - c[lo]) / np.sqrt(n[:, None].clip(1))
        h = (h - np.median(h[ok], axis=0)) / mad(h[ok], axis=0, scale="normal").clip(
            0.5
        )
        z = np.where(ok, h.min(1), -20)
        peaks = find_peaks(z, height=1.55, distance=max(1, int(0.7 * w / cadence)))[0]
        for i in peaks:
            center = (t[lo[i]] + t[hi[i] - 1]) * 0.5
            found.append((z[i], center, w))
    keep = []
    for z, x, w in sorted(found, reverse=True):
        if any(abs(x - b) < max(0.022, (a + w) * 0.44) for _, b, a in keep):
            continue
        keep.append((z, x, w))
        if len(keep) >= 56:
            break
    return keep, cadence


def pairs(data, g, sign):
    sec = data[0]
    peaks, cad = extrema(data, sign)
    if len(peaks) < 2:
        return []
    z, t, w = np.array(peaks).T
    pb = g["pb"]
    low = max(5.0, 4.1 * pb)
    high = 85.0
    x = pos(t, g)
    speed = tau / pb * np.cos(tau * (t - g["ep"]) / pb)
    u = np.array([-g["ratio"] * speed, (1 - g["ratio"]) * speed])
    da, db = g["da"], g["db"]
    # Enumerate assignments A and B in either time order, moving in the positive x direction.
    i, j = np.where(~np.eye(len(t), dtype=bool))
    dt = t[j] - t[i]
    v = (x[1, j] - x[0, i]) / dt
    period = pb * (tau / pb / v.clip(1e-9)) ** 3
    keep = (
        (period >= 0.54 * low)
        & (period <= 2.0 * high)
        & (abs(dt) > 0.036)
        & (abs(dt) < pb)
    )
    out = []
    for l in np.flatnonzero(keep):
        a, b = i[l], j[l]
        # Avoid a single broad event supplying both peaks.
        if abs(dt[l]) < 0.65 * (w[a] + w[b]):
            continue
        predicted = np.array(
            [
                2 * da / max(abs(v[l] - u[0, a]), 1e-5),
                2 * db / max(abs(v[l] - u[1, b]), 1e-5),
            ]
        )
        ratio = (predicted + cad) / (np.array([w[a], w[b]]) + cad)
        if not np.all((ratio > 0.30) & (ratio < 3.3)):
            continue
        rank = (
            min(z[a], z[b]) + 0.45 * (z[a] + z[b]) - 0.65 * np.sum(abs(np.log(ratio)))
        )
        out.append(
            dict(
                sector=sec,
                ta=t[a],
                tb=t[b],
                xa=x[0, a],
                xb=x[1, b],
                za=z[a],
                zb=z[b],
                wa=w[a],
                wb=w[b],
                cad=cad,
                velocity=v[l],
                speed_period=period[l],
                rank=rank,
                mid=0.5 * (t[a] + t[b]),
                tol=1.1 * cad + 0.32 * (w[a] + w[b]),
            )
        )
    return sorted(out, key=lambda r: -r["rank"])[:32]


def links(rows, g):
    pb = g["pb"]
    low = max(5.0, 4.1 * pb)
    high = 85.0
    if len(rows) < 2:
        return np.zeros((0, 4))

    def column(k):
        return np.array([v[k] for v in rows])

    t, vel, tol, ta, tb, xa, xb = [
        column(k) for k in ("mid", "velocity", "tol", "ta", "tb", "xa", "xb")
    ]
    vmin = tau / pb * (high / pb) ** (-1 / 3)
    vmax = tau / pb * (low / pb) ** (-1 / 3)
    frac = np.clip(tol / abs(tb - ta), 0.025, 0.24)
    a, b = np.triu_indices(len(rows), 1)
    sectors = column("sector")
    choose = (sectors[a] != sectors[b]) & (t[b] - t[a] > low - 0.5 * pb)
    a, b = a[choose], b[choose]
    vl = np.maximum(vmin, np.maximum(vel[a] * (1 - frac[a]), vel[b] * (1 - frac[b])))
    vh = np.minimum(vmax, np.minimum(vel[a] * (1 + frac[a]), vel[b] * (1 + frac[b])))
    take = vh >= vl
    if not take.any():
        return np.zeros((0, 4))
    a, b = a[take], b[take]
    l = pb * (tau / pb / vh[take]) ** 3
    h = pb * (tau / pb / vl[take]) ** 3
    start = np.maximum(1, np.floor((t[b] - t[a] - 0.65 * pb) / h).astype(int))
    stop = np.maximum(start, np.ceil((t[b] - t[a] + 0.65 * pb) / l).astype(int))
    n = stop - start + 1
    num = np.arange(n.sum()) + np.repeat(start - n.cumsum() + n, n)
    i, j = np.repeat(a, n), np.repeat(b, n)

    def centers(k, p):
        radius = (p / pb) ** (2 / 3)
        A = ta[k] - np.arcsin(xa[k] / radius) * p / tau
        B = tb[k] - np.arcsin(xb[k] / radius) * p / tau
        return (A + B) * 0.5, abs(A - B)

    trial = (t[j] - t[i]) / num
    keep = (trial >= 0.8 * low) & (trial <= high * 1.2)
    trial, i, j, num = [z[keep] for z in (trial, i, j, num)]
    for it in range(4):
        left, _ = centers(i, trial)
        right, _ = centers(j, trial)
        trial = (right - left) / num
    left, d1 = centers(i, trial)
    right, d2 = centers(j, trial)
    ok = (
        (trial >= low)
        & (trial <= high)
        & (d1 <= tol[i])
        & (d2 <= tol[j])
        & (abs(right - left - num * trial) < 0.0002)
    )
    return np.c_[trial[ok], left[ok], i[ok], j[ok]]


def seeds(data, g, sign):
    rows = [r for d in data for r in pairs(d, g, sign)]
    return rows, links(rows, g)


def real():
    files = read(Path("doublettrain.csv"))
    parameters = clocks()
    for r in systems():
        if r["tic"] in parameters:
            g = parameters[r["tic"]]
            obs = fetch(r, "train", files)
            yield r, g, obs


def run():
    for r, g, obs in real():
        data = prepare(obs, g)
        result = []
        for sign in (1, -1):
            pairs, candidates = seeds(data, g, sign)
            result.extend([len(pairs), len(candidates)])
        print(r["tic"], len(data), *result, flush=True)


if __name__ == "__main__":
    run()
