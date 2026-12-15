"""Transit and reverse-transit matched filters on the actual two-minute exposures."""

import subprocess
from pathlib import Path
import numpy as np
from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation
from compact109 import load, cache, sector
from planeshape import fits
from beatlist import read, write

# Shared widths for cool dwarfs and much denser hot subdwarfs.
widths = np.array(
    [
        0.010,
        0.013,
        0.017,
        0.022,
        0.028,
        0.036,
        0.046,
        0.060,
        0.078,
        0.102,
        0.133,
        0.174,
        0.225,
    ]
)
step = 1.0 / 360.0
pmin, pmax = 0.32, 16.0


def central(v, p):
    a = (
        4.20832
        * float(v["mass"]) ** (1 / 3)
        * np.asarray(p) ** (2 / 3)
        / float(v["radius"])
    )
    return (
        np.asarray(p)
        / np.pi
        * np.arcsin(np.minimum(0.98, (1 + 0.009158 / float(v["radius"])) / a))
    )


def prepare(name, injection=None):
    t, y = load(name)
    if len(t) < 800:
        return
    if injection is not None:
        p, e, d, h = injection
        u = abs((t - e + p / 2) % p - p / 2) / d
        y -= h * np.clip((0.5 - u) / 0.18, 0, 1)[:, None]
    # Remove isolated impulses. Short transits with several cadences are retained.
    diff = y - median_filter(y, size=(5, 1), mode="nearest")
    sig = median_abs_deviation(diff, axis=0, scale="normal")
    if min(sig) <= 0:
        return
    mask = (abs(diff) < 12 * sig).all(1)
    if mask.sum() >= 800:
        return t[mask], y[mask]


def standardize(out):
    ans = np.zeros(out.shape[:2] + (4,), dtype="f4")
    for i, z in enumerate(out):
        ok = z[:, 4] > 0
        if sum(ok) < 80:
            continue
        y = z[ok, :4] * np.sqrt(z[ok, 4:]).repeat(2, axis=1)
        sig = median_abs_deviation(y, axis=0, scale="normal")
        if min(sig) <= 0:
            continue
        ans[i, ok] = np.clip((y - np.median(y, axis=0)) / sig, -5.0, 5.0)
    return ans


def profile(name, ds=widths, injection=None):
    a = prepare(name, injection)
    if a is None:
        raise ValueError("empty " + name)
    t, y = a
    start = int(np.ceil(t[0] / step))
    grid = np.arange(start, int(t[-1] / step) + 1) * step
    out = fits(t, y, grid, ds)
    z = standardize(out)
    # Equal weight to raw and corrected light. Quadratic baselines get more
    # weight than straight lines for periodic stellar activity.
    score = 0.75 * z[:, :, :2].mean(axis=2) + 0.25 * z[:, :, 2:].mean(axis=2)
    score[(score == 0) & (out[:, :, 4] > 0)] = 1.0e-12
    return start, score


def trial(v, span):
    out = []
    for i, d in enumerate(widths):
        p = np.exp(np.arange(np.log(pmin), np.log(pmax), 0.31 * d / span))
        h = central(v, p)
        low = np.sqrt(d * widths[i - 1]) if i > 0 else 0
        high = np.sqrt(d * widths[i + 1]) if i + 1 < len(widths) else np.inf
        keep = np.zeros(len(h), bool)
        for scale in [0.56, 0.93, 1.26]:
            keep |= (low <= scale * h) & (scale * h < high)
        keep &= d < 0.13 * p
        if keep.any():
            out.append(np.column_stack([p[keep], np.full(sum(keep), i)]))
    return np.vstack(out)


def scan(v, injection=None):
    names = v["search"].split()
    strips = [profile(f, injection=injection) for f in names]
    t0 = strips[0][0]
    n = strips[-1][0] + strips[-1][1].shape[1] - t0
    z = np.zeros((len(widths), n), "f4")
    for start, a in strips:
        slit = z[:, start - t0 : start - t0 + a.shape[1]]
        assert not np.any(slit)
        slit[:] = a
    span = n * step
    g = trial(v, span)
    head = np.array([n, len(widths), len(g), 5, 6000], dtype="i4")
    blob = head.tobytes() + z.tobytes() + (g / [step, 1]).astype("f8").tobytes()
    h = np.frombuffer(
        subprocess.check_output(["./phase109"], input=blob), dtype="f8"
    ).reshape(-1, 6)
    out = []
    for sign, col in [(1, 0), (-1, 3)]:
        used = []
        for idx in np.argsort(-h[:, col], kind="stable"):
            p, j = g[idx]
            if h[idx, col] <= 0:
                break
            d = widths[int(j)]
            if any(abs(p / old - 1) < max(0.001, 2 * d / span) for old in used):
                continue
            epoch = (t0 + h[idx, col + 1]) * step
            epoch += p * np.rint((t0 * step + span / 2 - epoch) / p)
            used.append(p)
            out.append(
                dict(
                    tic=v["tic"],
                    sign=sign,
                    rank=len(used),
                    p=p,
                    epoch=epoch,
                    d=d,
                    score=h[idx, col],
                    n=int(h[idx, col + 2]),
                    span=span,
                    trials=len(g),
                )
            )
            if len(used) >= 10:
                break
    assert len(out) == 20
    return out


def inject(v):
    rng = np.random.default_rng(1827 + int(v["tic"]))
    p = np.exp(rng.uniform(np.log(0.52), np.log(8.2)))
    e = 4000 + p * rng.random()
    d = central(v, p) * rng.uniform(0.68, 1.0)
    # A nominal total signal to noise of 14 for complete coverage,
    # bounded below by a fraction of an Earth radius.
    count = len(v["search"].split()) * 19 / p
    flux = max(
        0.4 * float(v["earth_ppm"]), 14 * float(v["one"]) / np.sqrt(count * d * 24)
    )
    return p, e, d, flux


def benchmark(v):
    p, e, d, h = inject(v)
    table = scan(v, (p, e, d, h))
    result = []
    for r in table:
        if r["sign"] != 1:
            continue
        phase = abs((r["epoch"] - e + p / 2) % p - p / 2)
        if phase < 0.5 * d and abs(r["p"] / p - 1) * r["span"] < d:
            result.append(r)
    return dict(
        tic=v["tic"],
        p=p,
        epoch=e,
        width=d,
        ppm=h,
        recovered=int(bool(result)),
        rank=result[0]["rank"] if result else 0,
        score=result[0]["score"] if result else 0,
    )


if __name__ == "__main__":
    import sys, time

    start = time.monotonic()
    fields = read("latestars.csv")
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    v = fields[k]
    print(v["tic"], benchmark(v), time.monotonic() - start, flush=True)
