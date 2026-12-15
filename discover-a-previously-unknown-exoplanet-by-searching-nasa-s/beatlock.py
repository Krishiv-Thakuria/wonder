"""Audit the predicted Kepler transits against training windows and catalog intervals."""

from beatprofile import profiles, extract, durations
from beatlist import Path, read, write
from beatfetch import leg, path, quarter
from collections import defaultdict, Counter
import numpy as np
import sys, hashlib, gzip, io, csv


def key(r):
    return (r["kic"], int(r["sign"]), int(r["rank"]))


def ledger(mode):
    fields = {r["kic"] for r in read("beatstars.csv")}
    files = read("beatfiles_" + mode + ".csv")
    assert {v["kic"] for v in files} == fields
    assert (
        len(files)
        == len({r["sha"] for r in files})
        == len({(r["kic"], r["q"]) for r in files})
    )
    for v in files:
        k, q = v["kic"], int(v["q"])
        assert v["name"].startswith("kplr" + k.zfill(9) + "-")
        stamp = v["name"].split("-")[1].split("_")[0]
        assert quarter[stamp] == q and leg(q) == mode and len(v["sha"]) == 64
    print(mode, len(files), "products", sum(int(v["n"]) for v in files), "good samples")
    return {(v["kic"], int(v["q"])) for v in files}


def export(forecasts, partial=False):
    buf = io.StringIO()
    table = csv.writer(buf, lineterminator="\n")
    table.writerow(["kic", "sign", "rank", "t", "q", "pdc", "sap"])
    for v in read("beatstars.csv"):
        k = v["kic"]
        selected = [r for r in forecasts if r["kic"] == k]
        if not selected and partial:
            continue
        assert not any(path(k, q).exists() for q in range(1, 18, 3))
        prof, cycle, phase = profiles(k, "train")
        for r in selected:
            b = durations.index(float(r["width"]))
            t, q, z = extract(prof, b, r, cycle, phase)
            for mid, qu, y in zip(t, q, z):
                table.writerow([*key(r), mid, qu, *y])
    Path("beatwindows.csv.gz").write_bytes(
        gzip.compress(buf.getvalue().encode(), mtime=0)
    )


def verify(forecasts, partial=False):
    train = ledger("train") if not partial else None
    controls = {s["kic"] for s in read("beatstars.csv") if s["hidden"]}
    a = defaultdict(list)
    ph = {r["kic"]: r for r in read("beatphases.csv")}
    for v in read("beatscan.csv"):
        a[v["kic"]].append(v)
    assert len(a) == 76 and len(controls) == 32
    if not partial:
        selected = [r for r in read("beatpeaks.csv") if int(r["rank"]) <= 3]
        assert selected == forecasts
        for q in read("beatadaptive.csv"):
            assert q in selected
    events = defaultdict(list)
    with gzip.open("beatwindows.csv.gz", "rt") as h:
        for r in csv.DictReader(h):
            events[key(r)].append(r)
    assert len(forecasts) == len(events) == len(set(map(key, forecasts)))
    for r in forecasts:
        k, sign, rank = key(r)
        assert sign in (1, -1) and 1 <= rank <= 3
        band = a[k][int(r["band"])]
        p, e, d, m = map(float, (r["period"], r["epoch"], r["width"], r["mode"]))
        assert float(band["lo"]) - 1.0e-9 <= p <= float(band["hi"]) + 1.0e-9
        assert d in durations and m in (0.0, 0.5, 1.5)
        data = events[key(r)]
        t = np.array([float(x["t"]) for x in data])
        assert np.all(np.diff(t) > 0)
        u = e + p * np.rint((t - e) / p)
        y = u - m * d * np.sin(
            (u - 800) * 2 * np.pi / float(ph[k]["cycle"]) + float(ph[k]["phase"])
        )
        assert max(abs(y - t)) <= 0.0105, (r, max(abs(y - t)))
        n = len(data)
        assert int(r["n"]) == n >= 5
        quarters = set(int(x["q"]) for x in data)
        assert int(r["quarters"]) == len(quarters) >= 3
        assert all(leg(q) == "train" and (partial or (k, q) in train) for q in quarters)
        z = np.array([[float(x[f]) for f in ("pdc", "sap")] for x in data])
        assert np.sum(z.min(axis=1) > 0) == int(r["both"])
        assert abs(min(z.sum(axis=0)) / np.sqrt(n) - float(r["score"])) < 1.0e-6
    print(len(forecasts), "forecasts", sum(len(z) for z in events.values()), "windows")
    for sign in (1, -1):
        rows = [
            v for v in forecasts if key(v)[1:] == (sign, 1) and v["kic"] not in controls
        ]
        print(sign, len(rows), Counter(v["mode"] for v in rows))
        print(
            [
                (v["kic"], round(float(v["period"]), 5), round(float(v["score"]), 2))
                for v in sorted(rows, key=lambda v: -float(v["score"]))[:5]
            ]
        )


if __name__ == "__main__":
    partial = "--partial" in sys.argv
    if partial:
        predictions = [
            r
            for f in Path("beatpool").glob("*.csv")
            for r in read(f)
            if int(r["rank"]) <= 3
        ]
    else:
        predictions = read("beatpred.csv")
    if "--export" in sys.argv:
        export(predictions, partial)
    verify(predictions, partial)
    if not partial:
        print(hashlib.sha256(Path("beatpred.csv").read_bytes()).hexdigest())
