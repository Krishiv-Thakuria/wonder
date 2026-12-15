"""Reconstruct long-period TESS decisions from the recorded windows, clocks and maxima."""

from collections import defaultdict
from bisect import bisect_left
from math import sqrt
import csv
from pathlib import Path


def read(f):
    with open(f) as h:
        return list(csv.DictReader(h))


def key(r):
    return r["tic"], int(r["sign"]), int(r["rank"])


def check(control):
    base = "skipcontrol" if control else "skip"
    fixed = {
        key(r): r for r in read("skipcontrols.csv" if control else "skiptrain.csv")
    }
    slots = {
        (r["tic"], r["sector"])
        for r in read("testfiles109.csv")
        if r["sha256"] != "missing" and int(r["cadences"])
    }
    events = defaultdict(list)
    seen = set()
    for x in read(base + "events.csv"):
        k = key(x)
        r = fixed[k]
        assert (x["tic"], x["sector"]) in slots
        p, e, t = float(r["period"]), float(r["epoch"]), float(x["t"])
        j = round((t - e) / p)
        assert abs(t - e - j * p) <= 1 / 240 + 1e-7
        assert (k, j) not in seen
        seen.add((k, j))
        events[k].append((float(x["pdc"]), float(x["sap"])))
    if not control:
        m = read("skipmax.csv")
        assert [int(r["trial"]) for r in m] == list(range(1, 8193))
        survey = {
            leg: sorted(max(float(r[leg + "_dip"]), float(r[leg + "_rise"])) for r in m)
            for leg in ("first", "full")
        }
        assert all(a <= b for a, b in zip(survey["first"], survey["full"]))
    out = read(base + "held.csv")
    assert len(fixed) == len(out) == len(set(map(key, out)))
    for r in out:
        k = key(r)
        assert all(r[f] == v for f, v in fixed[k].items())
        a = events[k]
        n = len(a)
        pos = sum(min(z) > 0 for z in a)
        assert n == int(r["windows"]) and pos == int(r["positive"])
        scores = []
        omit = []
        for i, f in enumerate(["held_pdc", "held_sap"]):
            v = [u[i] for u in a]
            scores.append(sum(v) / sqrt(max(1, n)))
            assert abs(scores[-1] - float(r[f])) < 1.0e-7
            omit.append((sum(v) - max(v)) / sqrt(n - 1) if n >= 2 else 0.0)
        assert (
            abs(min(scores) - float(r["weak"])) < 1.0e-7
            and abs(min(omit) - float(r["leave"])) < 1.0e-7
        )
        good = pos >= 3 and min(scores) >= 3.5 and min(omit) >= 2
        assert int(good) == int(r["basic"])
        for leg in ["first", "full"]:
            if control or n < 3 or (leg == "first" and k[2] != 1):
                assert not r[leg + "_ge"] and r[leg + "_pass"] == "0"
                continue
            ge = 8192 - bisect_left(survey[leg], float(r["weak"]))
            assert int(r[leg + "_ge"]) == ge and int(r[leg + "_pass"]) == int(
                good and ge <= 408
            )
    print(base, len(out), "predictions", len(seen), "test windows")
    for sign in [1, -1]:
        a = [v for v in out if int(v["sign"]) == sign]
        print(
            sign,
            "with three windows",
            sum(int(v["windows"]) >= 3 for v in a),
            "basic",
            sum(int(v["basic"]) for v in a),
            "pass",
            sum(int(v["first_pass"]) or int(v["full_pass"]) for v in a),
        )
        if not control:
            print(
                [
                    (
                        r["toi"],
                        r["rank"],
                        round(float(r["period"]), 3),
                        round(float(r["weak"]), 2),
                        r["windows"],
                    )
                    for r in sorted(a, key=lambda v: -float(v["weak"]))[:3]
                ]
            )
    if control:
        m = {key(v): v["match"] == "1" for v in read("skipmatch.csv")}
        for r in out:
            if key(r)[1:] == (1, 1):
                print(
                    r["toi"],
                    m[key(r)],
                    r["windows"],
                    r["positive"],
                    round(float(r["weak"]), 2),
                    r["basic"],
                )


if __name__ == "__main__":
    check(False)
    check(True)
