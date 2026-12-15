"""Predict K2 transit times strictly from later TESS sectors, with known stars for calibration."""

import sys
from collections import Counter
from k2search import (
    predict,
    np,
    read,
    write,
    base,
    Path,
    widths,
    tick,
    extract,
    contrast as kcontrast,
    standardize,
)
from tesspredict import extraction, sector, cache
from scan109 import contrast, profile
from blindk2 import selected


def blocks(data, origin):
    out = []
    for sec, (t, y) in data.items():
        i = int((t[0] - origin) / tick)
        times = origin + np.arange(i, 1 + int((t[-1] - origin) / tick)) * tick
        z = np.array([profile(t, y, times, d) for d in widths])
        a = np.array([contrast(t, y, times, d)[0] for d in widths])
        out.append(dict(c=sec, start=i, ts=times, a=a, z=z, combo=z.mean(axis=-1)))
    return out


def forward_data(row, control):
    data = {}
    for f in row["tess"].split():
        z = extraction(f, row, control)
        if z is not None:
            data[sector(f)] = z
    return data


def train(row, control):
    data = forward_data(row, control)
    if len(data) < 2:
        return [], []
    inp = dict(row, periods="", masks="") if control else row
    raw, measurements = predict(inp, data, make_blocks=blocks)
    rename = {
        "k2_score": "score",
        "k2_corrected": "corrected",
        "k2_pointing": "raw",
        "campaign": "sector",
        "pointing_ppm": "raw_ppm",
        "pointing_z": "raw_z",
    }

    def change(records):
        return [{rename.get(k, k): v for k, v in r.items()} for r in records]

    return change(raw), change(measurements)


def k2fixed(data, row):
    p, e, d = [float(row[k]) for k in ("period", "epoch", "width")]
    t, y = data
    grid = np.arange(t[0], t[-1], tick)
    raw, good = kcontrast(t, y, grid, d)
    z = standardize(raw, good)
    times = np.arange((e - t[0]) % p, t[-1] - t[0], p)
    j = np.rint(times / tick).astype(int)
    zz = z[j[j < len(z)]]
    return zz[(zz != 0).any(axis=1)]


def clocks(r, v, t):
    p, e, d = [float(v[k]) for k in ("period", "epoch", "width")]
    span = float(v["baseline"])
    vals = []
    for mask in r["masks"].split("|"):
        op, oe, oh = map(float, mask.split(","))
        a = np.array([e, e + span, t])
        closest = e + np.rint((a - e) / p) * p
        delta = closest - (oe + np.rint((e - oe) / op) * op + np.rint((a - e) / p) * op)
        vals.append(
            (
                abs(p / op - 1),
                max(abs(delta[:2])) / ((d + oh / 24) / 2),
                abs(delta[2]) / ((d + oh / 24) / 2),
            )
        )
    return min(vals)


def controls():
    prev = [r for r in read(base / "twohosts.csv") if selected(r)]
    if "--first" in sys.argv:
        prev = prev[:15]
    if "--fetch" in sys.argv:
        from campaigns import examine
        from compact109 import collect

        Path("curves").mkdir(exist_ok=True)
        cache.mkdir(exist_ok=True)
        for row in prev:
            examine(row["epic"], int(row["campaigns"].split()[0]))
            for file in row["tess"].split():
                collect(file)
                print(row["epic"], sector(file), flush=True)
    defaults = {
        r["epic"]: r["period"]
        for r in read(base / "k2clocks.csv")
        if r["default"] == "1"
    }
    folder = Path("backcontrol")
    folder.mkdir(exist_ok=True)
    hits = []
    for r in prev:
        if not all((cache / (v + ".npz")).exists() for v in r["tess"].split()):
            continue
        dest = folder / (r["epic"] + ".csv")
        if not dest.exists():
            out, _ = train(r, True)
            if out:
                write(dest, out)
            else:
                print("no clock", r["epic"], flush=True)
                continue
        dips = [v for v in read(dest) if v["sign"] == "1"]
        if not dips:
            continue
        c = int(r["campaigns"].split()[0])
        data, _ = extract(r, c, True)
        if data is None:
            print("empty", r["epic"])
            continue
        center = np.median(data[0])
        diagnostics = [clocks(r, v, center) for v in dips]
        hits_tess = [a < 0.001 and b <= 1 for a, b, _ in diagnostics]
        hits_k2 = [a < 0.001 and b <= 1 and c0 <= 1 for a, b, c0 in diagnostics]
        key = dips[0]
        z = k2fixed(data, key)
        n = len(z)
        weak = (z.sum(axis=0) / np.sqrt(max(n, 1))).min()
        leave = (
            ((z.sum(axis=0) - z.max(axis=0)) / np.sqrt(n - 1)).min() if n > 1 else 0.0
        )
        out = dict(
            star=r["star"],
            **key,
            campaign=c,
            ref_period=defaults.get(r["epic"], ""),
            timing_k2=diagnostics[0][2],
            first_tess=int(hits_tess[0]),
            any_tess=int(any(hits_tess)),
            first_both=int(hits_k2[0]),
            any_both=int(any(hits_k2)),
            n=n,
            positive=int((z.min(axis=1) > 0).sum()),
            k2_lower=weak,
            drop=leave,
        )
        hits.append(out)
        print(
            out["star"],
            round(float(key["score"]), 2),
            out["first_tess"],
            out["first_both"],
            n,
            round(weak, 2),
            flush=True,
        )
    if hits:
        write("backknown.csv", hits)
        print(
            "used",
            len(hits),
            "out of",
            len(prev),
            Counter(
                (r["first_tess"], r["first_both"], bool(r["k2_lower"] >= 3))
                for r in hits
            ),
        )


if __name__ == "__main__":
    controls()
