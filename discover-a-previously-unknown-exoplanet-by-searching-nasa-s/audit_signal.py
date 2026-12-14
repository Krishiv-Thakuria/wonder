"""Offline numerical checks of the TOI-1438 tables, using only Python's standard library.
This is a consistency audit, not an independent reduction of telescope observations.
"""

from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev, median
import csv
from math import sqrt

base = Path(__file__).resolve().parent


def read(name):
    with (base / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def key(r):
    return int(r["sector"]), int(r["cycle"])


def report(tag, y):
    m = mean(y)
    se = stdev(y) / sqrt(len(y))
    print(f"{tag:24s} {len(y):4d}  {m:8.2f} +/- {se:5.2f} ppm")
    return m, se


def main():
    a = read("event1438")
    assert len(a) == len(set(map(key, a))) == 290
    assert len({r["sector"] for r in a}) == 38
    y = [float(r["corrected"]) for r in a]
    avg, se = report("Corrected", y)
    assert 106.5 < avg < 106.7 and 14.5 < se < 14.8 and sum(q > 0 for q in y) == 196
    report("Raw", [float(r["raw"]) for r in a])
    groups = defaultdict(list)
    for r, d in zip(a, y):
        groups[int(r["sector"])].append(d)
    removed = [(sum(y) - sum(b)) / (len(a) - len(b)) for b in groups.values()]
    print(
        "Omitting each sector, range in ppm",
        round(min(removed), 2),
        round(max(removed), 2),
    )
    simultaneous = defaultdict(list)
    for r in read("detectors1438"):
        if int(r["tic"]) != 229650439:
            simultaneous[key(r)].append(float(r["corrected"]))
    assert min(len(simultaneous[key(r)]) for r in a) >= 3
    report(
        "After field subtraction",
        [d - median(simultaneous[key(r)]) for d, r in zip(y, a)],
    )
    b = read("pixels1438")
    for label in ("inner", "b", "c", "opposite"):
        sample = [r for r in b if r["label"] == label]
        dep = [float(r["wide"]) for r in sample]
        report("48 arcsec " + label, dep)
        if label != "opposite":
            print(
                "Location (east,north) arcsec",
                *[
                    round(sum(float(r[k + "48"]) for r in sample) / sum(dep), 2)
                    for k in ("east", "north")
                ],
            )
    samples = read("eras1438")
    first = sorted(samples, key=lambda r: -float(r["held_score"]))[:3]
    assert len(samples) == 180 and {r["omitted"] for r in first} == {"0", "1", "2"}
    assert all(
        r["sign"] == "1" and abs(float(r["period"]) - 2.461786) < 0.00005 for r in first
    )
    print("Top three held predictions in days", *[r["period"] for r in first])
    for name in ("null1438", "nullall1438"):
        orig, *runs = read(name)
        peak = max(float(r["dip"]) for r in runs)
        assert len(runs) == 256 and peak < float(orig["dip"])
        print(name, orig["dip"], "vs shifted maximum", peak)
    tab = read("ground1438")
    assert len(tab) == 98
    pairs = []
    for u, v in zip(tab[::2], tab[1::2]):
        assert u["pair"] == v["pair"] and u["filtercode"] == v["filtercode"]
        if u["filtercode"] == "zg" or max(abs(float(u[k])) for k in ("dt", "old")) > 30:
            continue
        w = 1 / sum(float(z["nominal_err"]) ** 2 for z in (u, v))
        pairs.append((w * float(u["nominal"]), w * float(v["nominal"])))
    test, control = zip(*pairs)
    print(
        "ZTF red pairs",
        len(test),
        "flux loss percent",
        round(100 * (1 - sum(test) / sum(control)), 2),
    )
    assert len(pairs) == 20
    fit, *sims = read("physical1438")
    assert len(sims) == 500 and all(int(q["success"]) for q in sims)
    cal = read("clock1438")
    for q in cal:
        pred = (
            2457000
            + float(fit["btjd400"])
            + (int(q["cycle"]) - 400) * float(fit["period"])
        )
        assert abs(pred - float(q["mid_bjd_tdb"])) < 1e-6
    print("Checked", len(cal), "linear predictions. No atmospheric or visibility test.")


if __name__ == "__main__":
    main()
