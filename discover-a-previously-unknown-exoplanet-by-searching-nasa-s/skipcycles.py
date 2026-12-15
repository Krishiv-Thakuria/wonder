"""Sparse transits in a long, interrupted TESS time series."""

from scan109 import np, clean, profile, read, write, base, Path
from scipy.signal import find_peaks
import sys, subprocess
from compact109 import sector

day = 120
origin = 1000
length = day * 3400
widths = [0.06, 0.10, 0.16, 0.25, 0.38, 0.55]


def catalog(r):
    return [tuple(map(float, m.split(","))) for m in r["masks"].split("|")]


def unmask(r):
    keep = [s for s in r["masks"].split("|") if not 25 <= float(s.split(",")[0]) <= 300]
    # A distant dummy mask keeps the cleaning function unchanged for singletons.
    return dict(r, masks="|".join(keep) or "1000000,0,2")


def series(row, part):
    out = []
    for f in row[part].split():
        a = clean(row, f)
        if a is not None:
            out.append((sector(f), *a))
    return out


def make(parts, d):
    z = np.zeros((length, 2), dtype="f4")
    for s, t, y in parts:
        l = int(np.ceil((t[0] - origin) * day))
        u = int(np.floor((t[-1] - origin) * day)) + 1
        assert 0 <= l < u <= length
        z[l:u] = profile(t, y, origin + np.arange(l, u) / day, d)
    return z


def seeds(z, sign, d):
    rank = np.minimum(z[:, 0] * sign, z[:, 1] * sign)
    peaks = find_peaks(rank, height=2.15, distance=int(np.ceil(1.45 * d * day)))[0]
    return np.sort(peaks[np.argsort(-rank[peaks], kind="stable")[:72]]).astype("i4")


def solve(z, d, scale):
    # 0.28 to 1.65 of a circular central duration. Broad for grazing and eccentric orbits.
    lo = max(25, (d / (scale * 1.65)) ** 3)
    hi = min(300, (d / (scale * 0.28)) ** 3)
    if lo >= hi:
        return [], 0, 0
    buf = bytearray(np.array([length], "i4").tobytes())
    buf.extend((np.array([lo, hi], "f8") * day).tobytes())
    buf.extend(z.tobytes())
    groups = [seeds(z, sign, d) for sign in (1, -1)]
    for v in groups:
        buf.extend(np.array([len(v)], "i4").tobytes())
        buf.extend(v.tobytes())
    result = subprocess.check_output(["./skipcycles"], input=buf)
    return np.frombuffer(result, "f8").reshape((-1, 9)), len(groups[0]), len(groups[1])


def pull(z, l, r, h):
    p = (r - l) / h
    j = np.arange(-int((l + 0.5) / p), int((length - l) / p) + 2)
    idx = np.floor(l + j * p + 0.5).astype(int)
    idx = idx[(idx >= 0) & (idx < length)]
    return idx[(z[idx] != 0).any(axis=1)]


def one(row):
    scale = 0.0756 * float(row["radius"]) / float(row["mass"]) ** (1 / 3)
    parts = series(row, "train")
    sets = {}
    counts = []
    candidates = []
    for d in widths:
        z = make(parts, d)
        sets[d] = z
        out, up, down = solve(z, d, scale)
        counts.append(
            dict(
                tic=row["tic"],
                toi=row["toi"],
                d=d,
                dip_seeds=up,
                rise_seeds=down,
                n=len(out),
            )
        )
        if len(out):
            for sign in (1, -1):
                group = out[out[:, 0] == sign]
                for v in group[np.argsort(-group[:, 8], kind="stable")[:256]]:
                    candidates.append((d, v))
    results = []
    for sign in (1, -1):
        selected = []
        for d, v in sorted(candidates, key=lambda a: -a[1][8]):
            if v[0] != sign:
                continue
            l, r, h = map(int, v[1:4])
            idx = pull(sets[d], l, r, h)
            assert len(idx) == v[4]
            if any(
                (abs(idx[:, None] - other).min(axis=1) <= max(d, od) * day * 0.7).sum()
                * 2
                >= min(len(idx), len(other))
                for od, other in selected
            ):
                continue
            vals = sets[d][idx].astype(float) * sign
            assert np.isclose(
                min(vals.sum(0) - vals.max(0)) / np.sqrt(len(idx) - 1), v[8], atol=1e-8
            )
            selected.append((d, idx))
            results.append(
                dict(
                    tic=row["tic"],
                    toi=row["toi"],
                    sign=sign,
                    rank=len(selected),
                    period=(r - l) / h / day,
                    epoch=origin + l / day,
                    width=d,
                    first=l,
                    last=r,
                    steps=h,
                    n=int(v[4]),
                    both=int(v[5]),
                    pdc=v[6],
                    sap=v[7],
                    omit=v[8],
                )
            )
            if len(selected) >= 5:
                break
    return results, counts


def main(control):
    rows = read(base / "sample109.csv")
    if control:
        rows = [
            unmask(r) for r in rows if any(25 <= p <= 300 for p, e, d in catalog(r))
        ]
    label = "skipcontrols" if control else "skiptrain"
    pool = Path(label)
    pool.mkdir(exist_ok=True)
    results = []
    ledger = []
    for r in rows:
        f = pool / (r["tic"] + ".csv")
        g = pool / (r["tic"] + "-counts.csv")
        if not f.exists():
            answer, counts = one(r)
            write(g, counts)
            if answer:
                write(f, answer)
            else:
                f.write_text("")
        found = read(f)
        results.extend(found)
        ledger.extend(read(g))
        print(
            r["toi"],
            len(found),
            [
                (round(float(v["period"]), 5), round(float(v["omit"]), 2))
                for v in found
                if v["rank"] == "1"
            ],
            flush=True,
        )
    write(label + ".csv", results)
    write(label + "_counts.csv", ledger)


if __name__ == "__main__":
    main("--controls" in sys.argv)
