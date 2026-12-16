"""Transit search inward of a single small Kepler object.
Predict a periodic box and the fastest competing variation from training alone.
"""

from insideplan import prefix, source, write, targetlist
from raysearch import np, match, profile, refine, subprocess, exposure, Path, sys
from sunrise import clean, readcurve
from suncheck import parts, summarize
from collections import defaultdict


def series(files, star, unmask=False):
    a = []
    for r in files:
        t, y = readcurve(r)
        if not len(t):
            continue
        h = clean(t, y, [] if unmask else [star])
        if h is None:
            continue
        u, z, sd = h
        if len(u) >= 150 and np.all(sd > 0):
            a.append((int(r["q"]), u, np.clip(z, -6 * sd, 6 * sd), sd))
    return a


def coarse(a, star):
    origin = min(t[0] for _, t, *_ in a)
    span = max(t[-1] for _, t, *_ in a) - origin
    n = round(span / exposure) + 1
    # A chord roughly 80% as long as a central circular crossing.
    boundaries = (
        (np.arange(2, 14, 2) * exposure / 0.061) ** 3 * float(star["rho"]) / 1.408
    )
    windows = []
    for w, l, h in zip(range(1, 14, 2), np.r_[0, boundaries], np.r_[boundaries, 100]):
        lo = max(l, 0.48)
        hi = min(h, 16.0, 0.86 * float(star["p"]))
        if hi <= lo:
            continue
        per = np.exp(
            np.arange(np.log(lo), np.log(hi), 0.47 * max(1.7, w) * exposure / span)
        )
        windows.append((w, per))
    bank = np.stack([profile(a, w, origin, n) for w, _ in windows])
    grid = np.vstack(
        [
            np.column_stack([per / exposure, np.full(len(per), j)])
            for j, (w, per) in enumerate(windows)
        ]
    )
    head = np.array(
        [n, len(windows), len(grid), 12, int(np.ceil(grid[:, 0].max()))], dtype="i4"
    )
    result = subprocess.run(
        ["./phase109"],
        input=head.tobytes() + bank.tobytes() + grid.tobytes(),
        stdout=subprocess.PIPE,
        check=True,
    )
    scores = np.frombuffer(result.stdout, dtype="f8").reshape(-1, 2, 3)
    w = np.array([w for w, _ in windows])[grid[:, 1].astype(int)]
    return origin, span, w * exposure, grid[:, 0] * exposure, scores


def folded(a, r):
    period, e, d = [float(r[k]) for k in ["p", "e", "width"]]
    for q, t, y, sig in a:
        x = ((t - e) / period + 0.5) % 1 - 0.5
        # Exclude the predicted event even though its sign is known at training.
        use = abs(x) > min(0.32, 1.6 * (d + 0.25 * exposure) / period)
        yield q, t, y, sig, x, use


def competing(a, r):
    # Strongest single harmonic in the outside-of-event light, allowing independent
    # phases in every quarter. Exclude frequencies above the cadence Nyquist.
    length = 4096
    last = int(23.9 * float(r["p"]))
    power = np.zeros(last)
    for q, t, y, sig, x, use in folded(a, r):
        j = np.rint(length * x[use]).astype(int) % length
        z = y[use, 0] / sig[0]
        f = np.fft.rfft(np.bincount(j, weights=z - z.mean(), minlength=length))
        power += 2 * abs(f[1 : last + 1]) ** 2 / len(j)
    k = power.argmax()
    return int(k + 1), power[k]


def remove(a, r, m):
    out = []
    for q, t, y, sig, x, use in folded(a, r):
        f = m * 2 * np.pi * x
        X = np.column_stack([np.ones(len(t)), np.sin(f), np.cos(f)])
        w = np.linalg.lstsq(X[use], y[use], rcond=None)[0]
        out.append((q, t, y - X @ w, sig))
    return out


def score(a, r):
    return summarize(parts(a, r, int(r["sign"]))[0])["stat"]


def search(a, star):
    origin, span, ws, p, out = coarse(a, star)
    found = []
    for j, sign in enumerate([1, -1]):
        used = []
        for i in np.argsort(-out[:, j, 0]):
            if match(p[i], [float(star["p"])] + used):
                continue
            z, h, ct = out[i, j]
            e = origin + h * exposure
            e += round((origin + span / 2 - e) / p[i]) * p[i]
            seed = dict(
                kic=star["kic"],
                rank=len(used) + 1,
                sign=sign,
                z=z,
                ncycle=int(ct),
                seed_p=p[i],
                seed_e=e,
                seed_width=ws[i],
                trials=len(p),
            )
            r = refine(a, span, seed)
            m, pow1 = competing(a, r)
            r.update(harmonic=m, power=pow1, residual=score(remove(a, r, m), r))
            found.append(r)
            used.append(p[i])
            if len(used) >= 5:
                break
    assert len(found) == 10
    return found


def groups(batch, mode):
    grouped = defaultdict(list)
    for v in source(prefix(batch) + mode + ".csv"):
        grouped[v["kic"]].append(v)
    return grouped


def main(batch, partial=False):
    folder = Path("forecasts")
    folder.mkdir(exist_ok=True)
    table = []
    g = groups(batch, "train")
    records = defaultdict(list)
    for v in source(prefix(batch) + "index.csv"):
        records[v["kic"]].append(v)
    for star in targetlist(batch):
        k = star["kic"]
        if k not in g:
            continue
        assert (
            len(g[k]) == sum(v["sample"] == "train" for v in records[k])
            and len(records[k]) >= 13
        )
        file = folder / (k + ".csv")
        if not file.is_file():
            a = series(g[k], star)
            if len(a) < 5:
                print(k, "insufficient")
                continue
            out = search(a, star)
            write(file, out)
        out = source(str(file))
        assert len(out) == 10 and all(v["kic"] == k for v in out)
        print(
            k,
            len(g[k]),
            *[
                round(max(float(r["stat"]) for r in out if r["sign"] == s), 2)
                for s in ["1", "-1"]
            ],
            flush=True,
        )
        table.extend(out)
    print(len(table), "predictions", flush=True)
    if not partial:
        assert len(records) == 32
        write(prefix(batch) + "pred.csv", table)


if __name__ == "__main__":
    main(int(sys.argv[1]), "--partial" in sys.argv)
