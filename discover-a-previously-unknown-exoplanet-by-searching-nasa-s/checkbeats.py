"""Verify control comparisons from the released small tables, without downloading data."""

from beatlist import read
import numpy as np
from collections import Counter

stars = {v["kic"]: v for v in read("beatstars.csv") if v["hidden"]}
timings = {v["kic"]: v for v in read("beatcomparison.csv")}
assert len(stars) == 32 and len(timings) == 28
for method in ("fixed", "adaptive"):
    data = read("beat" + method + ".csv")
    assert len(data) == len(stars) and set(stars) == set(v["kic"] for v in data)
    periods = 0
    for v in data:
        k = v["kic"]
        assert int(v["sign"]) == int(v["rank"]) == 1
        assert np.isclose(min(float(v["pdc"]), float(v["sap"])), float(v["score"]))
        periods += abs(float(v["period"]) / float(stars[k]["hidden_p"]) - 1) < 0.001
        if k in timings:
            r = timings[k]
            prefix = "fixed_" if method == "fixed" else ""
            assert v["period"] == r[prefix + "period"]
            assert v["score"] == r[prefix + "score"]
    print(
        method,
        "period matches",
        periods,
        "of",
        len(data),
        "modes",
        Counter(r["mode"] for r in data),
    )
    hits = "fixed_hits" if method == "fixed" else "hits"
    time = "fixed_min" if method == "fixed" else "median_min"
    good = "fixed_match" if method == "fixed" else "timing_match"
    print(
        "timing matches",
        sum(int(r[good]) for r in timings.values()),
        "of",
        len(timings),
        "events",
        sum(int(r[hits]) for r in timings.values()),
        "of",
        sum(int(r["n"]) for r in timings.values()),
        "median minutes",
        np.median([float(r[time]) for r in timings.values()]),
    )
files = read("beatctrl_train.csv")
assert len(files) == len({v["sha"] for v in files})
assert set(stars) == set(v["kic"] for v in files)
assert not any(int(v["q"]) % 3 == 1 for v in files)
print(len(files), "training products", sum(int(r["n"]) for r in files), "samples")
for v in sorted(timings.values(), key=lambda x: float(x["depth"]))[:3]:
    print(
        v["name"], v["depth"], v["hits"], v["n"], v["mode"], round(float(v["score"]), 2)
    )
