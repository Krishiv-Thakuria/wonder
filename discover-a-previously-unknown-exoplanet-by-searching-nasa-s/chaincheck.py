"""Rebuild the published gap-search decisions without importing the search routines."""

from bisect import bisect_left
from pathlib import Path
from collections import defaultdict
from chainfetch import verify
from beatlist import read
import gzip, csv, math, hashlib, sys


def key(v):
    return v["kic"], int(v["slot"]), v["band"], int(v["sign"])


def verify_windows(part, clocks):
    tag = "chainwindows.csv.gz" if part == "train" else "chainevents.csv.gz"
    files = verify(part)
    group = defaultdict(list)
    with gzip.open(tag, "rt") as file:
        for r in csv.DictReader(file):
            assert (r["kic"], int(r["q"])) in files and key(r) in clocks
            group[key(r)].append(r)
    trial = {i: v for i, v in enumerate(read("chainpred.csv"), 1)}
    allowed = {
        (v["kic"], i, a, b)
        for i, v in trial.items()
        for a in ("narrow", "wide")
        for b in (1, -1)
    }
    assert set(clocks) <= allowed
    prefix = "" if part == "train" else "held_"
    for k, r in clocks.items():
        p, e, w, m = [float(r[f]) for f in ("period", "epoch", "width", "mode")]
        assert (
            m == 0
            and 100 <= e < 100 + p + 0.0001
            and w in (0.08, 0.14, 0.22, 0.34, 0.50)
        )
        bound = 0.001 if r["band"] == "narrow" else 0.01
        assert abs(p / float(trial[k[1]]["pred"]) - 1) < bound + 1e-10
        times = group[k]
        last = -math.inf
        pos = []
        for u in times:
            t = float(u["t"])
            assert (
                t - last > p - 0.011 and abs(t - e - p * round((t - e) / p)) < 0.005001
            )
            last = t
            assert max(abs(float(u[f])) for f in ["sap", "pdc"]) <= 5
            if min(float(u["sap"]), float(u["pdc"])) > 0:
                pos.append(u)
        n = len(times)
        nq = len({t["q"] for t in times})
        assert n == int(r[prefix + "n"]) and nq == int(r[prefix + "nq"])
        assert len(pos) == int(r[prefix + "positive"]) and len(
            {t["q"] for t in pos}
        ) == int(r[prefix + "positive_q"])
        if part == "train":
            assert n >= 5 and nq >= 3
        score = omit = float("inf")
        for f in ["sap", "pdc"]:
            z = [float(v[f]) for v in times]
            val = math.fsum(z) / math.sqrt(max(1, n))
            assert abs(val - float(r[prefix + f])) < 1e-7
            score = min(score, val)
            omit = min(
                omit, (math.fsum(z) - max(z)) / math.sqrt(n - 1) if n > 1 else 0.0
            )
        assert (
            abs(score - float(r[prefix + "score"])) < 1e-7
            and abs(omit - float(r[prefix + "omit"])) < 1e-7
        )
    print(
        part,
        len(clocks),
        "predictions",
        len(allowed) - len(clocks),
        "unfilled",
        sum(map(len, group.values())),
        "windows",
    )


def index(path):
    a = read(path)
    rows = {key(r): r for r in a}
    assert len(rows) == len(a)
    return rows


def run():
    sha = hashlib.sha256(Path("chainclocks.csv").read_bytes()).hexdigest()
    assert sha == Path("chainsha.txt").read_text().strip()
    train = index("chainclocks.csv")
    verify_windows("train", train)
    print(sha)
    if "--test" not in sys.argv:
        return
    test = index("chaintest.csv")
    assert set(test) == set(train)
    for k, r in test.items():
        assert all(r[f] == x for f, x in train[k].items())
    verify_windows("test", test)
    cut = read("chainmax.csv")
    assert [int(v["id"]) for v in cut] == list(range(1, 8193))
    for r in cut:
        assert all(
            float(r["first_" + s]) <= float(r["all_" + s]) for s in ["dip", "rise"]
        )
    thresholds = {
        tag: sorted(max(float(v[tag + "_dip"]), float(v[tag + "_rise"])) for v in cut)
        for tag in ("first", "all")
    }
    for r in test.values():
        val = float(r["held_score"])
        ok = (
            int(r["held_positive"]) >= 3
            and int(r["held_positive_q"]) >= 2
            and val >= 3.5
            and float(r["held_omit"]) >= 2
        )
        assert int(r["basic"]) == ok
        for tag, f in [("first", "primary"), ("all", "all")]:
            applies = tag == "all" or r["band"] == "narrow"
            z = 8192 - bisect_left(thresholds[tag], val)
            assert not applies or 0 <= int(r["own"]) <= z
            assert r[f + "_ge"] == (str(z) if applies else "")
            assert int(r[f + "_pass"]) == (applies and ok and z <= 408)
    for sign in ["1", "-1"]:
        vals = [r for r in test.values() if r["sign"] == sign]
        print(
            sign,
            [
                (col, sum(int(r[col]) for r in vals))
                for col in ("basic", "primary_pass", "all_pass")
            ],
        )


if __name__ == "__main__":
    run()
