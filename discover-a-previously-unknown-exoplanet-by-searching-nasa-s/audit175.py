"""Offline timing and position checks, plus optional exact regeneration from training only."""

from pathlib import Path
import csv, math, sys


def read(f):
    with open(f) as src:
        return list(csv.DictReader(src))


def regenerate():
    from scan109 import run, write
    from compact109 import cache, collect
    from binary175 import r

    cache.mkdir(exist_ok=True)
    for file in r["train"].split():
        collect(file)
    write("training175.csv", run(r))


def verify():
    p, e = 1.04918, 1354.72
    multiples = []
    for r in read("training175.csv"):
        if int(r["sign"]) == -1:
            continue
        per, mid = float(r["period"]), float(r["epoch"])
        multiple = round(per / p)
        multiples.append(multiple)
        centers = [
            mid + i * per
            for i in range(
                math.ceil((1300 - mid) / per), math.floor((4080 - mid) / per) + 1
            )
        ]
        offsets = [1440 * abs((v - e + p / 2) % p - p / 2) for v in centers]
        print(r["rank"], multiple, round(max(offsets), 1))
        assert max(offsets) < 1.43256 * 30
    assert sorted(multiples) == list(range(5, 11))
    for tag in ("short", "secondary", "b", "c", "d"):
        rows = [x for x in read("events175.csv") if x["label"] == tag]
        z = next(
            r
            for r in read("where175.csv")
            if r["sector"] == "all" and r["label"] == tag
        )
        assert int(z["n"]) == len(rows)
        for key in ["target", "near"]:
            v = sum(float(r[key]) for r in rows) / len(rows)
            assert (
                abs(
                    v - float(z[("target" if key == "target" else "neighbor") + "_ppm"])
                )
                < 0.001
            )
        print(tag, len(rows), z["east"], z["north"])
    a = read("historical175.csv")
    ranks = [
        int(r["faint_rank"]) for r in a if abs(float(r["primary_hours"])) < 1.43256 / 2
    ]
    print("Gaia", len(a), sorted(ranks))
    assert sorted(ranks) == [1, 2]


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        regenerate()
    verify()
