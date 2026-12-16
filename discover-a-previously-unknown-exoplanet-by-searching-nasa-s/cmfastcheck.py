"""Check predicted times, coverage and gains in CM Draconis fast-cadence tables."""

import csv
import statistics
from pathlib import Path


def read(file):
    path = Path(file)
    if not path.is_file():
        path = Path(__file__).with_name(file)
    return list(csv.DictReader(path.open()))


def run():
    rows = read("cmfast.csv")
    samples = read("cmfast_points.csv")
    assert len(rows) == 52 and len({r["sha"] for r in rows}) == 13
    for key in ["sap", "pdc"]:
        v = [r for r in rows if r["key"] == key]
        assert len(v) == len({(r["sector"], r["star"]) for r in v}) == 26
        failed = [(r["sector"], r["star"]) for r in v if float(r["gain"]) <= 0]
        assert failed == [("52", "1")]
        for r in v:
            b = [
                z
                for z in samples
                if z["sector"] == r["sector"] and z["star"] == r["star"]
            ]
            assert sum(int(z["count"]) for z in b) == int(r["n"])
            if r["sector"] == "56":
                match = next(
                    z
                    for z in read("cmreserve.csv")
                    if z["star"] == r["star"]
                    and z["key"] == key
                    and int(z["shift"]) == 0
                )
                assert abs(float(r["peak"]) - float(match["mid"])) < 1e-9
        good = [r for r in v if min(int(r["left"]), int(r["right"])) >= 20]
        print(
            key,
            "positive",
            len(v) - len(failed),
            "two sides",
            sum(float(r["gain"]) > 0 for r in good),
            "of",
            len(good),
            "median multiple",
            statistics.median(float(r["factor"]) for r in v),
        )


if __name__ == "__main__":
    run()
