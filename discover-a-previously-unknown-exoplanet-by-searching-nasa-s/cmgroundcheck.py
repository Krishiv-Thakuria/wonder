"""Check common exposures and comparison stars for the ground coverage report."""

import csv
from pathlib import Path
from statistics import median, mean
from math import isclose, sqrt, log10


def read(name):
    return list(csv.DictReader(Path(__file__).with_name(name).open()))


def run():
    a = read("cmground.csv")
    assert len(a) == 483 and sum(v["instrument"] == "Gaia G" for v in a) == 69
    assert all(
        float(v["nearest"]) > 120
        for v in read("cmgroundfiles.csv")
        if v["instrument"] == "MEarth"
    )
    z = [v for v in a if float(v["original"]) > 1]
    target = {v["exposure"] for v in z}
    assert len(z) == len(target) == 4 and all(r["instrument"] == "ZTF g" for r in z)
    for key in ["sap0", "pdc0", "sap6", "pdc6"]:
        assert {r["exposure"] for r in a if float(r[key]) > 1} == (
            target if key.endswith("0") else set()
        )
    g = read("cmzg.csv")
    time = mean(float(r["btjd"]) for r in z)
    same = [v for v in g if abs(float(v["btjd"]) - time) < 0.35]
    assert {v["expid"] for v in same} == target
    signal = mean(-2500 * log10(1 - float(r["original"]) * 1e-6) for r in z)
    err = 250 * sqrt(sum(float(r["err"]) ** 2 for r in z))
    for r in read("cmzcheck.csv"):
        name = r["sample"]
        ref = [
            float(v["mag"])
            for v in g
            if v["expid"] not in target
            and (
                name not in ["nearby_dates", "both"]
                or abs(float(v["btjd"]) - time) <= 45
            )
            and (
                name not in ["similar_phase", "both"] or float(v["phase_offset"]) < 0.05
            )
        ]
        assert len(ref) == int(r["n"])
        observed = 1000 * (mean(float(v["mag"]) for v in same) - median(ref))
        assert isclose(observed, float(r["observed"]), abs_tol=1e-7)
        print(name, len(ref), round(observed, 3), "mmag")
    print("Expected", round(signal, 3), "reported error on mean", round(err, 3), "mmag")


if __name__ == "__main__":
    run()
