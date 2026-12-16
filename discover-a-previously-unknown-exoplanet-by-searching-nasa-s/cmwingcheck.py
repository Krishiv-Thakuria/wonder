"""Recalculate the eclipse-margin comparison from the recorded individual exposures."""

import csv
from math import sqrt, isclose
from pathlib import Path


def read(name):
    f = Path(name)
    if not f.is_file():
        f = Path(__file__).with_name(name)
    return list(csv.DictReader(f.open()))


def cost(v):
    return 2 * 1.8**2 * (sqrt(1 + (v / (1200 * 1.8)) ** 2) - 1)


def run():
    a = read("cmwing.csv")
    data = read("cmwing_points.csv")
    assert len(a) == len(set(v["shift"] for v in a)) == 17
    for r in a:
        gains = []
        for k in ["sap", "pdc"]:
            cells = [
                v
                for v in data
                if v["shift"] == r["shift"]
                and v["key"] == k
                and 43 <= float(v["minute"]) <= 56
            ]
            assert len(cells) == int(r["n"]) >= 5
            y = [float(v["resid"]) for v in cells]
            m = [float(v["model"]) for v in cells]
            g = sum(cost(z) - cost(z - f) for z, f in zip(y, m))
            assert isclose(g, float(r[k + "_gain"]), abs_tol=1e-8)
            assert isclose(-sum(y) / len(cells), float(r[k + "_drop"]), abs_tol=1e-7)
            assert isclose(-sum(m) / len(cells), float(r["predicted"]), abs_tol=1e-7)
            gains.append(g)
        assert isclose(min(gains), float(r["score"]), abs_tol=1e-8)
    v = next(z for z in a if z["shift"] == "0")
    rank = 1 + sum(float(r["score"]) > float(v["score"]) for r in a)
    print(
        "Rank",
        rank,
        "of",
        len(a),
        "points",
        v["n"],
        "average drops",
        v["sap_drop"],
        v["pdc_drop"],
        "model",
        v["predicted"],
    )
    assert rank == 2 and min(float(v[k]) for k in ["sap_drop", "pdc_drop", "score"]) > 0


if __name__ == "__main__":
    run()
