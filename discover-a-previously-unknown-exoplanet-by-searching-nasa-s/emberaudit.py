"""Recheck fast-cadence choices and recompute repeat decisions from event tables."""

import csv, sys, math
from pathlib import Path
from collections import Counter, defaultdict


def read(name):
    f = Path(name + ".csv")
    if not f.exists():
        f = Path(__file__).with_name(f.name)
    with f.open() as h:
        return list(csv.DictReader(h))


def key(r):
    return (r["tic"], r["sign"], r["rank"], r.get("method", "original"))


def near(a, b):
    assert abs(float(a) - b) < 1.0e-6, (a, b)


def eligible(r):
    return (
        float(r["score"]) >= 7.6
        and min(float(r["raw"]), float(r["corr"])) >= 6
        and float(r["drop"]) >= 5.8
        and int(r["n"]) >= 4
        and int(r["positive"]) > 0.6 * int(r["n"])
    )


def audit(band, held):
    plan = {r["tic"]: r for r in read("emberplan") if r["band"] == band}
    rows = read("ember_" + band)
    assert set(r["tic"] for r in rows) == set(plan)
    src = {key(r): r for r in rows}
    assert len(src) == len(rows)
    seen = set()
    for r in rows:
        assert r["file"] == plan[r["tic"]]["search"] and len(r["sha"]) == 64
        seen.add((r["tic"], r["sha"], r["file"], r["points"]))
        near(r["all"], (float(r["raw"]) + float(r["corr"])) * 0.5)
        near(r["score"], min(float(r["all"]), float(r["drop"]) + 1.4))
        assert int(r["n"]) >= 3 and int(r["positive"]) <= int(r["n"])
    assert len(seen) == len({z[1] for z in seen}) == len(plan)
    original = [r for r in rows if eligible(r)]
    print("trained", len(plan), len(src), sum(int(z[-1]) for z in seen), "samples")
    if not original:
        return
    both = read("emberlocked_" + band)
    assert len(both) == len({key(r) for r in both})
    assert [
        {k: r[k] for k in rows[0]} for r in both if r["method"] == "original"
    ] == original
    for r in both:
        q = src[key(r)[:3] + ("original",)]
        assert eligible(q)
        if r["method"] == "centers":
            assert int(r["centers"]) >= 4
            assert all(q[k] == r[k] for k in q if k not in ("epoch", "period"))
    print(
        "predictions",
        len(original),
        len(both),
        "stars",
        len({r["tic"] for r in both}),
        Counter((r["method"], r["sign"]) for r in both),
    )
    print("per star", sorted(Counter(r["tic"] for r in both).items()))
    if not held:
        return
    limit = {"bright": 0.025, "medium": 0.015, "faint": 0.010}[band]
    for suffix, forecasts in [(band, original), ("both_" + band, both)]:
        test = read("embertest_" + suffix)
        trace = read("embertrace_" + suffix)
        index = {key(r): r for r in forecasts}
        assert set(index) == set(key(r) for r in test) and len(test) == len(index)
        groups = defaultdict(list)
        for r in trace:
            groups[key(r)].append(r)
        for r in test:
            pred = index[key(r)]
            assert (
                r["file"] == plan[r["tic"]]["hold"]
                and r["sha"] != pred["sha"]
                and len(r["sha"]) == 64
            )
            near(r["p"], float(pred["period"]))
            near(r["epoch"], float(pred["epoch"]))
            near(r["width"], float(pred["duration"]))
            assert abs(float(r["delta_sec"])) <= float(r["half_sec"]) + 1.0e-6
            v = groups[key(r)]
            n = len(v)
            assert int(r["n"]) == n == len({z["cycle"] for z in v})
            for z in v:
                near(
                    z["predicted_time"],
                    float(r["epoch"]) + int(z["cycle"]) * float(r["earlier_p"]),
                )
            zs = [(float(z["z_sap"]), float(z["z_corr"])) for z in v]
            positive = sum(min(z) > 0 for z in zs)
            assert positive == int(r["positive"])
            vals = [(a + b) / 2 for a, b in zs]
            raw, corr = [sum(z[j] for z in zs) / math.sqrt(max(n, 1)) for j in [0, 1]]
            near(r["raw"], raw)
            near(r["corr"], corr)
            full = sum(vals) / math.sqrt(max(n, 1))
            near(r["full"], full)
            drop = (sum(vals) - max([0.0] + vals)) / math.sqrt(max(n - 1, 1))
            near(r["drop"], drop)
            stat = min(full, drop + 1.4) if n >= 3 else -100.0
            near(r["stat"], stat)
            gate = (
                stat >= 6.4
                and drop >= 4.5
                and min(raw, corr) >= 5.5
                and n >= 4
                and positive > 0.60 * n
            )
            assert int(r["gate"]) == gate and int(r["forecasts"]) == len(test)
            ge = int(r["ge"])
            assert 0 <= ge <= 131072 if gate else ge == -1
            tail = min(1.0, len(test) * (ge + 1) / 131073.0) if gate else 1.0
            near(r["tail"], tail)
            assert int(r["repeat"]) == int(gate and tail <= limit)
        passed = [r for r in test if int(r["repeat"])]
        print(
            suffix,
            len(test),
            len(trace),
            len(passed),
            "passes",
            Counter((r["tic"], r["sign"]) for r in passed),
        )


if __name__ == "__main__":
    audit(sys.argv[1], "--held" in sys.argv)
