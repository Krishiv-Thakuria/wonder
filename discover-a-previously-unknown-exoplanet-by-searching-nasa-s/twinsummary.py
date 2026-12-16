"""Audit sample disjointness and reproduce the two signs in the comparison."""

from compact109 import read, Path, base, sector
import numpy as np, sys


def source(f):
    return read(Path(f) if Path(f).exists() else base / f)


def summary(held=False):
    files = {}
    stars = source("twinlist.csv")
    for phase in ("train", "test"):
        files[phase] = {name for r in stars for name in r[phase].split()}
        if phase == "train" or held:
            obs = source("twin_" + phase + ".csv")
            assert {r["name"] for r in obs} == files[phase] and all(
                sector(r["name"]) == int(r["sector"]) for r in obs
            )
            print(phase, len(obs), sum(int(r["n"]) for r in obs))
    assert not files["train"] & files["test"]
    pred = source("twinpred.csv")
    total = sum(
        int(r["trials"])
        for r in pred
        if r["way"] == "1" and r["sign"] == "1" and r["rank"] == "1"
    )
    print(len(stars), len(pred), total)
    ident = lambda r: tuple(r[k] for k in ("tic", "way", "sign", "rank"))
    old = {ident(r): r for r in source("twinscores.csv")}
    assert len(old) == len(pred) == 1008
    data = source("twinheld.csv") if held else list(old.values())
    if held:
        null = np.sort([float(r["z"]) for r in source("twinmax.csv")])
        assert len(null) == 32768
        print("95% threshold", np.quantile(null, 0.95))
    for f, r in zip(pred, data):
        assert (
            ident(r) == ident(f)
            and float(r["p"]) == float(f["p"])
            and float(r["e"]) == float(f["e"])
        )
        if held:
            neighbor = old[ident(r)]
            n = len(null) - np.searchsorted(null, float(r["score"]))
            tail = (n + 1) / (len(null) + 1)
            assert abs(tail - float(r["tail"])) < 1e-10
            passed = (
                tail <= 0.05
                and float(r["score"]) >= 4.5
                and int(r["cycles"]) >= 2
                and int(r["positive"]) >= 0.65 * int(r["sectors"])
                and float(neighbor["score"]) >= 3
                and int(neighbor["cycles"]) >= 2
            )
            assert int(r["passed"]) == passed
    for sign in ["1", "-1"]:
        q = sorted(
            [r for r in data if r["sign"] == sign], key=lambda r: -float(r["score"])
        )
        print(
            sign,
            "score>=3",
            sum(float(r["score"]) >= 3 for r in q),
            "passes",
            sum(int(r.get("passed", "0")) for r in q) if held else "unopened",
        )
        for part in [
            [r for r in q if r["way"] != "0"],
            [r for r in q if r["way"] == "0"],
        ]:
            a = part[0]
            print(a["tic"], a["way"], a["p"], a["score"], a.get("tail", ""))


if __name__ == "__main__":
    summary("--held" in sys.argv)
