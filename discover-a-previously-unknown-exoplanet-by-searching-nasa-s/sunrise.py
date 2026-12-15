"""Kepler inner-planet search. Use several short harmonics and integrate over an exposure."""

import hashlib
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import requests
from scipy import fft
from scipy.ndimage import gaussian_filter1d
from scipy.stats import median_abs_deviation as mad

from beatfetch import cloud_location, get, unpack
from beatlist import read, write

base = Path(__file__).resolve().parent
exposure = 29.4244 / 1440
zero = 860.0


def manifests():
    pool = defaultdict(list)
    for src in ["beat", "chain"]:
        for group in ["train", "test"]:
            for v in read(base / (src + "files_" + group + ".csv")):
                k = v["kic"]
                pool[k].append(v)
    for k, rows in pool.items():
        rows.sort(key=lambda v: int(v["q"]))
        assert len({v["q"] for v in rows}) == len(rows)
    return pool


def make():
    from chainlist import catalog

    by = catalog()
    pool = manifests()
    write("sunmasks.csv", [r for k in sorted(pool) for r in by[k] if r["p"] > 0])


def rows_for(k, rows, mode):
    return [
        v
        for i, v in enumerate(rows)
        if v["kic"] == k and (mode == "all" or (i % 4 == 1) == (mode == "check"))
    ]


def aux(k, q):
    return Path("sunquarters") / (str(k) + "_" + str(q) + ".npz")


def fetch(v, s):
    k, q = v["kic"], int(v["q"])
    f = aux(k, q)
    if not f.exists():
        f.parent.mkdir(exist_ok=True)
        data = get(s, cloud_location(k)[0] + v["name"])
        sha = hashlib.sha256(data).hexdigest()
        assert sha == v["sha"]
        t, y = unpack(data, k, q)
        a = f.with_suffix(".new.npz")
        np.savez_compressed(a, t=t, y=y, sha=sha)
        a.replace(f)
    return f


def readcurve(v):
    k, q = v["kic"], int(v["q"])
    f = aux(k, q)
    for option in [
        Path("../beats/quarters") / f.name,
        Path("../chains/quarters") / f.name,
    ]:
        if not f.exists() and option.exists():
            f = option
    with np.load(f) as h:
        assert str(h["sha"]) == v["sha"] and len(h["t"]) == int(v["n"])
        return h["t"], h["y"].astype(float).T


def mask(t, targets):
    ok = np.ones(len(t), bool)
    for a in targets:
        p, e, d = [float(a[k]) for k in ("p", "t", "dur")]
        ok &= abs((t - e + p / 2) % p - p / 2) > min(0.20 * p, 1.1 * d / 24 + exposure)
    return ok


def clean(t, y, targets):
    ok = mask(t, targets)
    if sum(ok) < 130:
        return None
    t = t[ok]
    y = (y[ok] / np.median(y[ok], axis=0) - 1) * 1e6
    idx = np.rint((t - t[0]) / exposure).astype(int)
    assert np.all(np.diff(idx) > 0)
    use = np.ones(len(t), bool)
    for _ in range(3):
        g = np.zeros((idx[-1] + 1, 3))
        g[idx[use]] = np.column_stack([np.ones(use.sum()), y[use]])
        q = gaussian_filter1d(g, 0.155 / exposure, axis=0, mode="constant")[idx]
        z = y - q[:, 1:] / np.maximum(0.04, q[:, :1])
        keep = q[:, 0] > 0.36
        sig = mad(z[keep], axis=0, scale="normal")
        use = keep & (abs(z) < 4 * sig).all(1)
    return t[keep], z[keep], sig


def series(files, targets):
    a = []
    for v in files:
        t, y = readcurve(v)
        h = clean(t, y, targets)
        if h is not None:
            a.append((int(v["q"]), *h))
    return a


def spectrum(a):
    n = 2**21
    grid = np.zeros(n)
    weights = []
    for _, t, z, sig in a:
        w = 1 / sig[0]
        u = (t - zero) * 128
        j = np.floor(u).astype(int)
        f = u - j
        vals = -np.clip(0.8 * z[:, 0] / sig[0] + 0.2 * z[:, 1] / sig[1], -6.0, 6.0) * w
        weights.append(len(t) * w * w)
        # Cubic Lagrange deposition at the native barycentric times.
        for i, q in enumerate(
            [
                -f * (f - 1) * (f - 2) / 6,
                (f + 1) * (f - 1) * (f - 2) / 2,
                -(f + 1) * f * (f - 2) / 2,
                (f + 1) * f * (f - 1) / 6,
            ]
        ):
            np.add.at(grid, (j + i - 1) % n, q * vals)
    F = fft.rfft(grid) / np.sqrt(sum(weights))
    return F


def frequencies():
    # Trial frequencies in units of 1/131072 cycles per day.
    return np.r_[
        np.arange(54614, 131072),
        np.arange(131072, 262144, 2),
        np.arange(262144, 595782, 4),
    ]


def duration(rho, p):
    # rho in g cm^-3. Search a representative chord including the transit edges.
    return np.clip(0.060 * p ** (1 / 3) * (rho / 1.408) ** (-1 / 3), 0.023, 0.14 * p)


def fold(F, rho, fr, limit=5.0):
    # Evaluate all trial midpoints with short inverse transforms.
    h = np.arange(3, 32)
    results = []
    for j in range(0, len(fr), 4096):
        v = fr[j : j + 4096]
        freq = v / 131072.0
        p = 1 / freq
        a = v[:, None] * h
        f = a / 131072.0
        i = np.minimum(a // 8, len(F) - 2)
        g = F[i] + (F[i + 1] - F[i]) * ((a % 8) / 8)
        # A single sine should not trigger a search on many multiples of its period.
        g /= np.maximum(1.0, abs(g) / limit)
        c = np.sinc(f * duration(rho, p)[:, None]) * np.sinc(f * exposure)
        c[f > 46] = 0.0
        y = np.zeros((len(v), 33), complex)
        y[:, 3:32] = g * c
        y /= np.sqrt(2 * np.sum(c * c, axis=1))[:, None]
        z = fft.irfft(y, n=64, axis=1, norm="forward")
        results.append(np.column_stack([z.max(1), z.argmax(1), -z.min(1), z.argmin(1)]))
    return np.vstack(results)


def blind(a, rho, skip=()):
    f = frequencies()
    x = fold(spectrum(a), rho, f)
    rows = []
    for s, col in [(1, 0), (-1, 2)]:
        used = []
        for j in np.argsort(-x[:, col]):
            p = 131072.0 / f[j]
            if any(abs(q / p - 1) < 0.0007 for q in used):
                continue
            if any(abs(q / p - 1) < 0.002 for q in skip):
                continue
            used.append(p)
            rows.append(
                {
                    "sign": s,
                    "rank": len(used),
                    "p": p,
                    "e": zero + x[j, col + 1] * p / 64,
                    "width": duration(rho, p),
                    "z": x[j, col],
                    "index": f[j],
                    "phase": int(x[j, col + 1]),
                }
            )
            if len(used) == 12:
                break
    return rows


def stars():
    masks = defaultdict(list)
    for r in read(
        "sunmasks.csv" if Path("sunmasks.csv").exists() else base / "sunmasks.csv"
    ):
        masks[r["kic"]].append(r)
    return masks


def controls():
    return [
        v
        for rows in stars().values()
        for v in rows
        if v["name"] and 0.22 <= float(v["p"]) < 2.4
    ]


if __name__ == "__main__":
    if "--make" in sys.argv:
        make()
    if "--fetch" in sys.argv:
        files = manifests()
        ks = sorted(files) if "--all" in sys.argv else [u["kic"] for u in controls()]
        with requests.Session() as s:
            for k in ks:
                for q in files[k]:
                    fetch(q, s)
                print(k, len(files[k]), flush=True)
