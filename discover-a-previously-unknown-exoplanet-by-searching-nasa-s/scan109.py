"""Search the training sectors of each new host for additional transit sequences."""

import subprocess, time
from compact109 import load, cache, write, np, Path, base, read
from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation

D = np.array([0.04, 0.06, 0.09, 0.135, 0.2, 0.30])
tick = 1 / 72
ex = [0.25, 1 / 3, 0.5, 2 / 3, 1, 1.5, 2, 3, 4]


def clean(row, f):
    t, y = load(f)
    good = np.ones(len(t), bool)
    for m in row["masks"].split("|"):
        p, e, h = map(float, m.split(","))
        good &= abs((t - e + p / 2) % p - p / 2) > min(
            0.20 * p, max(0.065, 1.15 * h / 24)
        )
    t, y = t[good], y[good]
    if len(t) < 800:
        return
    # Remove isolated outliers, keeping identical quality and time masks for both products.
    z = y - median_filter(y, size=(101, 1), mode="nearest")
    good = (abs(z) < 8 * median_abs_deviation(z, axis=0, scale="normal")).all(1)
    if good.sum() < 800:
        return
    return t[good], y[good]


def contrast(t, values, times, d):
    # Mean in a central box vs the line through the two sideband means, at mean central time.
    c = np.vstack(
        [
            np.zeros((1, 1 + values.shape[1])),
            np.cumsum(np.column_stack((t - t[0], values)), axis=0),
        ]
    )

    def region(a, b):
        i, j = np.searchsorted(t, [times + a * d, times + b * d])
        return (c[j] - c[i]) / np.maximum(1, j - i)[:, None], j - i

    left, n1 = region(-1.64, -0.70)
    middle, n2 = region(-0.50, 0.50)
    right, n3 = region(0.70, 1.64)
    ok = np.minimum(np.minimum(n1, n3), n2) >= d * 720 * 0.50
    frac = (middle[:, 0] - left[:, 0]) / np.maximum(right[:, 0] - left[:, 0], 0.1 * d)
    y = left[:, 1:] + frac[:, None] * (right[:, 1:] - left[:, 1:]) - middle[:, 1:]
    return y, ok


def profile(t, y, times, d):
    depth, ok = contrast(t, y, times, d)
    good = depth[ok]
    if len(good) < 80:
        return np.zeros_like(depth)
    med = np.median(good, axis=0)
    scale = median_abs_deviation(good, axis=0, scale="normal")
    z = (depth - med) / np.maximum(1.0, scale)
    z[~ok, :] = 0
    return np.clip(z, -4.5, 4.5)


def grid(row, span):
    p = np.exp(np.arange(np.log(0.72), np.log(25), 0.016 / span))
    keep = np.ones(len(p), bool)
    for p0 in map(float, row["periods"].split()):
        for r in ex:
            keep &= abs(p / (p0 * r) - 1) > 0.002
    p = p[keep]
    R, M = float(row["radius"]), float(row["mass"])
    ideal = p / np.pi * R * 0.00465047 / (M * (p / 365.25) ** 2) ** (1 / 3)
    parts = []
    for factor in [0.64, 1.0]:
        idx = np.argmin(abs(np.log(ideal[:, None] * factor / D)), axis=1)
        ok = D[idx] < 0.11 * p
        parts.append(np.column_stack((p[ok], idx[ok])))
    return np.unique(np.vstack(parts), axis=0)


def search(a, g):
    hdr = np.array([a.shape[1], len(a), len(g), 8, 2000], dtype=np.int32)
    inp = (
        hdr.tobytes()
        + a.astype("f4").tobytes()
        + (g / [tick, 1]).astype("f8").tobytes()
    )
    result = subprocess.check_output(["./phase109"], input=inp)
    return np.frombuffer(result, dtype="f8").reshape((len(g), 6))


def run(row):
    k = row["tic"]
    pieces = [a for f in row["train"].split() if (a := clean(row, f)) is not None]
    assert len(pieces) >= 4, k
    t0 = np.floor(pieces[0][0][0]) - 1
    ts = np.arange(t0, pieces[-1][0][-1] + 1, tick)
    z = np.zeros((len(D), len(ts)))
    for t, y in pieces:
        i, j = np.searchsorted(ts, [t[0], t[-1]])
        for q, d in enumerate(D):
            z[q, i:j] = profile(t, y[:, 0:1], ts[i:j], d)[:, 0]
    periods = grid(row, np.ptp(ts))
    scans = search(z, periods)
    rows = []
    for sign, idx in [(1, 0), (-1, 3)]:
        selected = []
        for i in np.argsort(-scans[:, idx], kind="stable"):
            p, j = periods[i]
            if any(abs(p / ref - 1) < 0.001 for ref in selected):
                continue
            selected.append(p)
            score, phase, events = scans[i, idx : idx + 3]
            d = D[int(j)]
            rows.append(
                dict(
                    tic=k,
                    toi=row["toi"],
                    sign=sign,
                    rank=len(selected),
                    period=p,
                    epoch=t0 + phase * tick,
                    width=d,
                    train_score=score,
                    events=int(events),
                )
            )
            if len(selected) == 6:
                break
    return rows


def main():
    root = Path("screen109")
    root.mkdir(exist_ok=True)
    rows = read(base / "sample109.csv")
    allrows = []
    for row in rows:
        k = row["tic"]
        f = root / (k + ".csv")
        if not all((cache / (name + ".npz")).exists() for name in row["train"].split()):
            print(k, "not yet available", flush=True)
            continue
        if not f.exists():
            start = time.monotonic()
            r = run(row)
            assert len(r) == 12
            write(f, r)
            print(
                k,
                round(time.monotonic() - start, 1),
                round(r[0]["train_score"], 2),
                round(r[6]["train_score"], 2),
                flush=True,
            )
        allrows.extend(read(f))
    if len(allrows) == len(rows) * 12:
        write("predictions109.csv", allrows)


if __name__ == "__main__":
    main()
