"""Audit all independent TESS measurements, counts, maxima and decision rules offline."""

from pathlib import Path
from math import sqrt, isclose
from collections import defaultdict
from bisect import bisect_left
import csv, gzip, re, sys

folder = Path(__file__).parent


def load(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def table(label):
    return load(folder / (label + ".csv"))


def key(r):
    return r["epic"], r["sign"], r["rank"]


def verify(prefix, sample, compressed=True):
    forecasts = table("k2predictions" if prefix == "mission" else "driftforecast")
    index = {key(r): r for r in forecasts}
    scores = table(prefix + "test")
    assert len(scores) == len(index) == len(forecasts)
    assert {key(r) for r in scores} == index.keys()
    trial = table(prefix + "max")
    assert [int(v["trial"]) for v in trial] == list(range(1, 8193))
    if prefix == "extra":
        first = table("missionmax")
        for x, y in zip(first, trial):
            assert all(float(x[k]) <= float(y[k]) for k in x if k != "trial")
    top, all_trials = [
        sorted(max(float(r[stem + "_dip"]), float(r[stem + "_rise"])) for r in trial)
        for stem in ["first", "all"]
    ]
    assert all(v <= w for v, w in zip(top, all_trials))
    bygroup = defaultdict(list)
    file = folder / (prefix + "events.csv")
    if compressed:
        handle = gzip.open(str(file) + ".gz", "rt")
    else:
        handle = file.open()
    with handle as src:
        for v in csv.DictReader(src):
            original = index[key(v)]
            assert v["tic"] == original["tic"] and (v["tic"], v["sector"]) in sample
            p, e = map(float, [original["period"], original["epoch"]])
            assert abs((float(v["btjd"]) - e + p / 2) % p - p / 2) <= 1 / 288 + 1.0e-7
            bygroup[key(v)].append(v)
    passes = []
    eligible = []
    nwin = 0
    for r in scores:
        k = key(r)
        assert all(r[name] == v for name, v in index[k].items())
        a = bygroup[k]
        n = len(a)
        nwin += n
        pos = sum(min(float(v["corrected_z"]), float(v["raw_z"])) > 0 for v in a)
        sec = len({v["sector"] for v in a})
        assert [pos, sec, n] == [
            int(r[h]) for h in ["positive", "sectors", "cycles_tess"]
        ]
        measured = []
        dropped = []
        for m in ["corrected", "raw"]:
            v = [float(b[m + "_z"]) for b in a]
            val = sum(v) / sqrt(max(n, 1))
            assert isclose(val, float(r[m]), abs_tol=2.0e-8)
            measured.append(val)
            dropped.append((sum(v) - max(v)) / sqrt(n - 1) if n > 1 else 0.0)
        lower = float(r["lower"])
        drop = float(r["drop"])
        assert abs(min(measured) - lower) < 2e-8 and abs(min(dropped) - drop) < 2e-8
        allowed = n >= 4 and sec >= 2 and pos >= 3 and lower >= 3 and drop >= 2
        if allowed:
            eligible.append(r)
        broad = 8192 - bisect_left(all_trials, lower)
        assert int(r["all_exceed"]) == broad
        wide = allowed and (1 + broad) / 8193 <= 0.05
        assert int(r["wide_pass"]) == wide
        primary = False
        if prefix == "mission":
            if r["rank"] == "1":
                count = 8192 - bisect_left(top, lower)
                assert int(r["first_exceed"]) == count
                primary = allowed and (1 + count) / 8193 <= 0.05
            else:
                assert r["first_exceed"] == ""
            assert int(r["primary_pass"]) == primary
        if primary or wide:
            passes.append(r)
    print(
        prefix,
        len(scores),
        "predictions",
        nwin,
        "windows",
        len(eligible),
        "eligible",
        len(passes),
        "flagged",
    )
    for sign in ["1", "-1"]:
        subset = [r for r in scores if r["sign"] == sign]
        print(
            sign,
            len(subset),
            "coverage",
            sum(int(v["cycles_tess"]) >= 4 and int(v["sectors"]) >= 2 for v in subset),
            "eligible",
            sum(v["sign"] == sign for v in eligible),
            "pass",
            sum(v["sign"] == sign for v in passes),
        )
        best = max(subset, key=lambda r: float(r["lower"]))
        print(
            "best",
            best["epic"],
            best["rank"],
            best["period"],
            best["lower"],
            best["all_exceed"],
        )
    print("shift cutoffs", top[-409], all_trials[-409])
    return passes


def run():
    global folder
    generate = "--pack" in sys.argv
    if generate:
        folder = Path()
    files = table("tessepochs")
    mapping = {f: v["tic"] for v in table("twohosts") for f in v["tess"].split()}
    assert len(files) == len(mapping) == 540
    assert {r["file"]: r["tic"] for r in files} == mapping
    assert all(re.fullmatch("[a-f0-9]{64}", r["sha256"]) for r in files)
    assert len({v["sha256"] for v in files}) == 540
    print("TESS cadences", sum(int(v["cadences"]) for v in files))
    sample = {(v["tic"], v["sector"]) for v in files}
    for prefix in ["mission", "extra"]:
        f = folder / (prefix + "events.csv")
        if generate:
            Path(str(f) + ".gz").write_bytes(gzip.compress(f.read_bytes(), mtime=0))
        verify(prefix, sample)
    known = table("missionknown")
    assert len(known) == 35
    print("known weak at least 3", sum(float(v["lower"]) >= 3 for v in known))
    print(
        "known leading timing and score",
        sum(v["first_overlap"] == "1" and float(v["lower"]) >= 3 for v in known),
    )
    print(
        "known timing misses but high",
        sum(v["first_overlap"] != "1" and float(v["lower"]) >= 3 for v in known),
    )


if __name__ == "__main__":
    run()
