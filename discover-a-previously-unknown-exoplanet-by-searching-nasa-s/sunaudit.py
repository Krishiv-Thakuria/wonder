"""Rebuild Kepler comparison scores from the published quarter contributions."""

import csv
import math
from collections import defaultdict
from pathlib import Path


def load(f):
    with (Path(__file__).resolve().parent / f).open() as h:
        return list(csv.DictReader(h))


def key(v):
    return v["kic"], v["method"], v["sign"], v["rank"]


def near(x, y):
    assert math.isclose(float(x), float(y), rel_tol=1e-7, abs_tol=1e-7), (x, y)


def score(rows):
    return [
        sum(float(v[k]) for v in rows)
        / math.sqrt(max(1e-25, sum(float(v["info"]) for v in rows)))
        for k in ["c", "r"]
    ]


def check():
    pool = defaultdict(list)
    for source in ("beat", "chain"):
        for group in ("train", "test"):
            for v in load(source + "files_" + group + ".csv"):
                pool[v["kic"]].append(int(v["q"]))
    allowed = {k: set(sorted(a)[1::4]) for k, a in pool.items() if len(a) >= 8}
    assert len(allowed) == 123 and sum(map(len, allowed.values())) == 511
    a = defaultdict(list)
    for v in load("sunquarters_hold.csv"):
        a[key(v)].append(v)
    pred = {}
    for j, f in enumerate(["sunpredict.csv", "suntiming.csv"]):
        for r in load(f):
            pred[key(dict(**r, method=str(j)))] = r
    tests = load("sunhold.csv")
    assert (
        set(pred) == set(a) == set(map(key, tests)) and len(pred) == len(tests) == 1581
    )
    for r in tests:
        k = key(r)
        for u, v in [
            ("p", "p"),
            ("e", "e"),
            ("width", "width"),
            ("training", "stat"),
            ("fourier", "z"),
        ]:
            near(r[u], pred[k][v])
        b = a[k]
        assert len(b) == len({v["q"] for v in b})
        assert {int(v["q"]) for v in b} <= allowed[k[0]]
        n = sum(float(v["info"]) > 1e-19 for v in b)
        pos = sum(min(float(v["r"]), float(v["c"])) > 0 for v in b)
        assert n == int(r["nq"]) and pos == int(r["positive"])
        c, d = score(b)
        near(c, r["corrected"])
        near(d, r["raw"])
        stat = (
            min(c, d, 1.6 + min(min(score(b[:i] + b[i + 1 :])) for i in range(len(b))))
            if n >= 2
            else -1e6
        )
        near(stat, r["stat"])
        for tag, num in [("depth", "pdc_num"), ("sap", "sap_num")]:
            near(
                r[tag],
                sum(float(v[num]) for v in b)
                / max(1e-25, sum(float(v["weight"]) for v in b)),
            )
        high = int(r["ge"])
        assert 0 <= int(r["individual"]) <= high <= 65536
        adj = min(1, (high + 1) * 123 / 65537)
        near(adj, r["adjusted"])
        keep = (
            adj <= 0.05
            and stat >= 4
            and n >= 2
            and pos >= 0.75 * n
            and float(r["training"]) >= 4
            and float(r["fourier"]) >= 5.5
        )
        assert keep == bool(int(r["passed"]))
    print(
        "checks",
        len(tests),
        sum(map(len, a.values())),
        "contributions",
        sum(int(v["passed"]) for v in tests),
        "pass",
    )
    for sig in ["1", "-1"]:
        h = [v for v in tests if v["sign"] == sig]
        print(
            sig,
            len(h),
            sum(float(v["stat"]) >= 4 for v in h),
            "at least four, minimum adjusted",
            min(float(v["adjusted"]) for v in h),
        )


if __name__ == "__main__":
    check()
