"""Reconstruct every frozen CHEOPS score from its archived events."""

import csv, gzip, hashlib
from beatlist import read, Path
from collections import defaultdict
import numpy as np


def check():
    clocks = read("visitpred.csv")
    assert (
        hashlib.sha256(Path("visitpred.csv").read_bytes()).hexdigest()
        == Path("visitsha.txt").read_text().strip()
    )
    assert len(clocks) == 50 and clocks[:10] == read("visitpred_332064670.csv")
    allowed = {(r["tic"], r["name"]) for r in read("trojanfiles_cheops.csv")}
    by = defaultdict(list)

    def key(v):
        return v["tic"], v["sign"], v["rank"]

    with gzip.open("visitevents.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            assert (r["tic"], r["file_key"]) in allowed
            by[key(r)].append(r)
    assert len(by) == len(set(key(v) for v in clocks)) == 50
    for r in clocks:
        a = by[key(r)]
        n = len(a)
        assert n == int(r["n"]) == len(set(v["cycle"] for v in a)) and n >= 6
        assert len(set(v["file_key"] for v in a)) == int(r["nv"]) >= 4
        for v in a:
            u = float(r["epoch"]) + float(r["period"]) * int(v["cycle"])
            assert abs(u - float(v["mid"])) <= 0.5 / 480 + 1e-8
        z = np.array([[float(v["z1"]), float(v["z2"])] for v in a])
        assert (abs(z) <= 5).all() and int(sum(z.min(1) > 0)) == int(r["positive"])
        assert np.isclose(float(r["score"]), min(z.sum(0)) / np.sqrt(n))
        assert np.isclose(
            float(r["omit"]), min(np.sort(z, axis=0)[:-1].sum(0)) / np.sqrt(n - 1)
        )
        if r["rank"] == "1":
            print(
                r["tic"],
                r["sign"],
                round(float(r["period"]), 6),
                n,
                round(float(r["score"]), 3),
            )
    print(len(by), "predictions", sum(map(len, by.values())), "windows")


if __name__ == "__main__":
    check()
