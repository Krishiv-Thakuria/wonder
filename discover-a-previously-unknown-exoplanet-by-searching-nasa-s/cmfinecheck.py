"""Summarize two fast-cadence contrasts against the same stellar phase on other dates."""

from pathlib import Path
import csv
import numpy as np


def read(name):
    path = Path(name)
    if not path.is_file():
        path = Path(__file__).with_name(name)
    return list(csv.DictReader(path.open()))


def run():
    cal = read("cmfinecal.csv")
    a = read("cmfine.csv")
    assert len(cal) == 13
    print("matching", sum(int(v["n"]) for v in cal))
    for k in ["beta", "scale", "sigma", "intra"]:
        print(k, np.round(np.percentile([float(v[k]) for v in cal], [0, 50, 100]), 5))
    keep = [v for v in a if int(v["shift"]) == 0]
    assert len(keep) == 26
    sectors = sorted({int(v["sector"]) for v in keep})
    rng = np.random.default_rng(271828)
    idx = []
    for s in sectors:
        shifts = sorted({int(v["shift"]) for v in a if int(v["sector"]) == s})
        idx.append((s, shifts, rng.integers(len(shifts), size=131072)))
    for k in ["main", "high", "low", "edge"]:
        total = sum(float(v[k]) for v in keep)
        each = [sum(float(v[k]) for v in keep if int(v["star"]) == j) for j in [1, 2]]
        sims = np.zeros(131072)
        per = []
        for s, shifts, q in idx:
            rows = [v for v in a if int(v["sector"]) == s]
            assert len(rows) == 2 * len(shifts)
            value = np.array(
                [sum(float(v[k]) for v in rows if int(v["shift"]) == j) for j in shifts]
            )
            sims += value[q]
            per.append(value[shifts.index(0)])
        print(
            k,
            "sum",
            round(total, 3),
            "stars",
            np.round(each, 2),
            "visits",
            sum(x > 0 for x in per),
            "min omit",
            round(total - max(per), 3),
            "null mean / sd",
            np.round([sims.mean(), sims.std()], 2),
            "exceed",
            np.count_nonzero(sims >= total - 1e-8),
        )
        if k == "edge":
            w = sum(float(v["weight"]) for v in keep)
            print("edge ratio", round(total / w, 3), "ideal norm", round(np.sqrt(w), 3))
        else:
            amp = sum(float(v[k + "_slope"]) for v in keep) / sum(
                float(v[k + "_curv"]) for v in keep
            )
            print("approximate amplitude ratio", round(amp, 3))
            if k == "main":
                print("visit gains", np.round(per, 1))
    print("comparison pairs", len(a) // 2)


if __name__ == "__main__":
    run()
