"""Rebuild TESS ranking statistics and both clocks before any K2 test."""

import math, collections, csv, gzip, hashlib, sys
from pathlib import Path


def read(f):
    with open(f) as h:
        return list(csv.DictReader(h))


def near(a, b, tol=1.0e-8):
    assert abs(float(a) - float(b)) < tol, (a, b)


def key(v):
    return (v["epic"], v["tic"], int(v["sign"]), int(v["rank"]))


def verify(pred, events):
    by = collections.defaultdict(list)
    for r in events:
        by[key(r)].append(r)
    assert len(pred) == len({key(v) for v in pred}) == len(by)
    visits = 0
    for v in pred:
        rows = by[key(v)]
        n = len(rows)
        assert n == int(v["cycles"]) and n >= 6
        p, e, d, b = [float(v[k]) for k in ("period", "epoch", "width", "baseline")]
        sign = int(v["sign"])
        sectors = collections.defaultdict(list)
        assert sign in [-1, 1] and 1 <= int(v["rank"]) <= 8
        assert len({(r["cycle"], r["sector"]) for r in rows}) == n
        for r in rows:
            near(float(r["center"]), e + int(r["cycle"]) * p, 0.5 / 96 + 1e-8)
            val = sign * (float(r["corrected_z"]) + float(r["raw_z"])) / 2
            near(val, r["combined_z"])
            sectors[r["sector"]].append(val)
        assert (
            sum(
                len(z) >= 2 and sum(z) >= 1.25 * math.sqrt(len(z)) - 1.0e-5
                for z in sectors.values()
            )
            >= 2
        )
        visits += len(sectors)
        for col in ("corrected", "raw"):
            near(sign * sum(float(z[col + "_z"]) for z in rows) / math.sqrt(n), v[col])
        near((float(v["corrected"]) + float(v["raw"])) / 2, v["score"], 1.0e-5)
        x, y = float(v["offset_a"]), float(v["offset_b"])
        assert max(abs(x), abs(y)) <= 0.480001 * d
        for delta in [x, y]:
            near(delta / d * 25, round(delta / d * 25))
        near(p * (1 + (y - x) / b), v["fit_period"])
        near(e + x, v["fit_epoch"])
    print("clocks", len(pred), "windows", len(events), "sector visits", visits)


def check():
    stars = read("backhosts.csv")
    if "--partial" in sys.argv:
        dirs = [Path("backscan") / v["epic"] for v in stars]
        done = [p for p in dirs if (p / "count.txt").exists()]
        print(len(done), "complete fields")
        verify(
            [
                r
                for p in done
                if (p / "pred.csv").exists()
                for r in read(p / "pred.csv")
            ],
            [r for p in done if (p / "ev.csv").exists() for r in read(p / "ev.csv")],
        )
        return
    counts = read("backcounts.csv")
    ledger = read("backfiles.csv")
    clocks = read("backpred.csv")
    with gzip.open("backwindows.csv.gz", "rt") as h:
        events = list(csv.DictReader(h))
    assert len(ledger) == len(set(v["sha256"] for v in ledger)) == 917
    assert {(r["epic"], r["tic"], f) for r in stars for f in r["tess"].split()} == {
        (r["epic"], r["tic"], r["file"]) for r in ledger
    }
    assert len(counts) == len(stars) == 256
    shape = collections.Counter((r["epic"], r["tic"]) for r in clocks)
    for s, c in zip(stars, counts, strict=True):
        k = (s["epic"], s["tic"])
        assert k == (c["epic"], c["tic"]) and int(c["count"]) == shape[k]
    print(
        "samples",
        sum(int(r["cadences"]) for r in ledger),
        "counts",
        collections.Counter(v["count"] for v in counts),
    )
    verify(clocks, events)
    print(
        "clocks sha256", hashlib.sha256(Path("backpred.csv").read_bytes()).hexdigest()
    )


if __name__ == "__main__":
    check()
