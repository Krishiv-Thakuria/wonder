"""Check the held-sector results directly from their event and shift tables, offline."""

from bisect import bisect_left
from collections import defaultdict
from math import sqrt, isclose
from pathlib import Path
import csv, gzip, sys, re


def read(f):
    with open(f) as file:
        return list(csv.DictReader(file))


def key(r):
    return r["tic"], r["sign"], r["rank"]


def weaker(a):
    return min(sum(float(r[f]) for r in a) for f in ("corrected_z", "raw_z")) / sqrt(
        max(1, len(a))
    )


def main():
    base = Path(__file__).parent
    local = "--pack" in sys.argv
    folder = Path() if local else base
    reserved = {
        f: v["tic"] for v in read(base / "sample109.csv") for f in v["test"].split()
    }
    files = read(folder / "testfiles109.csv")
    assert {r["file"]: r["tic"] for r in files} == reserved
    assert len(files) == len(reserved) == len({r["sha256"] for r in files}) == 612
    assert all(
        re.fullmatch("[0-9a-f]{64}", r["sha256"])
        and int(r["sector"]) == int(r["file"].split("-")[1][1:])
        for r in files
    )
    pairs = {(r["tic"], r["sector"]) for r in files if int(r["cadences"]) > 0}
    fixed = {key(r): r for r in read(base / "predictions109.csv")}
    rows = read(folder / "held109.csv")
    assert set(fixed) == set(map(key, rows)) and len(rows) == len(fixed) == 720
    trial = read(folder / "shifts109.csv")
    assert list(range(1, 8193)) == [int(x["draw"]) for x in trial]
    draws = []
    for subset in ("first", "all"):
        draws.append(
            sorted(
                max(float(r[subset + "_" + s]) for s in ("dip", "rise")) for r in trial
            )
        )
    assert all(
        float(r["all_" + s]) >= float(r["first_" + s])
        for r in trial
        for s in ("dip", "rise")
    )
    grouped = defaultdict(list)
    packed = folder / "events109.csv.gz"
    if local:
        packed.write_bytes(
            gzip.compress((folder / "events109.csv").read_bytes(), mtime=0)
        )
    seen = set()
    with gzip.open(packed, "rt") as f:
        for v in csv.DictReader(f):
            forecast = fixed[key(v)]
            assert (v["tic"], v["sector"]) in pairs and v["period"] == forecast[
                "period"
            ]
            p, e, t = map(float, (v["period"], forecast["epoch"], v["time"]))
            assert abs((t - e + p / 2) % p - p / 2) <= 1 / 144 + 1.0e-7
            event = key(v), v["sector"], round((t - e) / p)
            assert event not in seen
            seen.add(event)
            grouped[key(v)].append(v)
    for r in rows:
        assert all(r[f] == s for f, s in fixed[key(r)].items())
        a = grouped[key(r)]
        sectors = {v["sector"] for v in a}
        assert len(a) == int(r["cycles"]) and len(sectors) == int(r["sectors"])
        for col in ("corrected", "raw"):
            score = sum(float(v[col + "_z"]) for v in a) / sqrt(max(1, len(a)))
            assert isclose(float(r[col]), score, abs_tol=1.0e-7)
        z = weaker(a)
        drop = (
            min([z] + [weaker([v for v in a if v["sector"] != s]) for s in sectors])
            if len(sectors) < int(r["available"])
            else min(weaker([v for v in a if v["sector"] != s]) for s in sectors)
        )
        assert (
            abs(z - float(r["weak"])) < 1.0e-7
            and abs(drop - float(r["omit_sector"])) < 1.0e-7
        )
        check = len(a) >= 6 and len(sectors) >= 3 and drop >= 2 and z >= 3
        for j, (flag, tag) in enumerate(
            [("primary_pass", "first_exceed"), ("wide_pass", "all_exceed")]
        ):
            if j == 0 and r["rank"] != "1":
                assert r[tag] == "" and r[flag] == "0"
                continue
            exceed = 8192 - bisect_left(draws[j], float(r["weak"]))
            assert int(r[tag]) == exceed and int(r[flag]) == int(
                check and (1 + exceed) / 8193 <= 0.05
            )
    print(
        len(files),
        "files",
        sum(int(v["cadences"]) for v in files),
        "cadences",
        len(seen),
        "events",
    )
    print("maxima cutoffs", *(a[-409] for a in draws))
    for sign in ("1", "-1"):
        v = sorted(
            [r for r in rows if r["sign"] == sign], key=lambda r: -float(r["weak"])
        )
        print(
            sign,
            len(v),
            "passes",
            sum(int(r["primary_pass"]) for r in v),
            sum(int(r["wide_pass"]) for r in v),
        )
        for r in v[:5]:
            print(
                *(
                    r[q]
                    for q in (
                        "toi",
                        "rank",
                        "period",
                        "weak",
                        "omit_sector",
                        "first_exceed",
                        "all_exceed",
                    )
                )
            )


if __name__ == "__main__":
    main()
