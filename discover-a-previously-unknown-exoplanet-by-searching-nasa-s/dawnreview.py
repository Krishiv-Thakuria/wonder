"""Independently audit the manifests, cuts and quarter sums with the Python standard library."""

import csv
import sys
import math
from pathlib import Path
from collections import Counter, defaultdict

base = Path(__file__).resolve().parent
names = ["dawn", "ray", "curve"]


def load(name):
    p = Path(name)
    with (p if p.exists() else base / p).open() as f:
        return list(csv.DictReader(f))


def key(v):
    return v["kic"], v["sign"], v["rank"]


def audit(group, hold):
    suf = f"{group:02}_"
    prefix = "dawn" + suf
    fields = load(prefix + "fields.csv")
    train = load(prefix + "train.csv")
    index = load(prefix + "index.csv")
    kics = {v["kic"] for v in load("dawnplan.csv") if int(v["group"]) == group}
    assert kics == {v["kic"] for v in index}
    counts = Counter(v["kic"] for v in index)
    ids = {k for k in kics if counts[k] >= 9}
    assert len(fields) == len(ids) and ids == {v["kic"] for v in fields}
    test = []
    for k in kics:
        f = sorted((v for v in index if v["kic"] == k), key=lambda v: int(v["q"]))
        assert len(f) == len({v["q"] for v in f})
        assert all((v["sample"] == "check") == (i % 3 == 1) for i, v in enumerate(f))
    if hold:
        test = load(prefix + "check.csv")
    for phase, files in [("train", train), ("check", test)]:
        if not files:
            continue
        assert {v["name"] for v in files} == {
            v["name"] for v in index if v["kic"] in ids and v["sample"] == phase
        }
        assert all(v["sample"] == phase for v in files)
    assert len(train + test) == len({v["sha"] for v in train + test})
    print(
        "group",
        group,
        "eligible",
        len(fields),
        "training",
        len(train),
        "comparison",
        sum(int(v["check"]) for v in fields),
        "rows",
        sum(int(v["n"]) for v in train + test),
    )
    prior = load("ray" + suf + "cross.csv")
    total = []
    for name in names:
        stem = name + suf
        forecast = {key(v): v for v in load(stem + "pred.csv")}
        x = {key(v): v for v in prior if v["mode"] == name}
        assert forecast.keys() == x.keys() and len(x) == 8 * len(ids)
        assert all(
            v["p"] == x[k]["p"] and v["e"] == x[k]["e"] for k, v in forecast.items()
        )

        def allowed(v):
            return float(v["stat"]) >= 4 and float(v["z"]) >= 5.5

        keep = Counter(v["sign"] for v in forecast.values() if allowed(v))
        print(
            name,
            len(x),
            "eligible signs",
            keep["1"],
            keep["-1"],
            "largest training",
            round(max(float(v["stat"]) for v in forecast.values()), 2),
            "near period",
            sum(float(v["period_difference"]) <= 0.001 for v in x.values()),
        )
        if not hold:
            continue
        out = {key(v): v for v in load(stem + "out.csv")}
        assert forecast.keys() == out.keys()
        raw = defaultdict(list)
        for v in load(stem + "quarter.csv"):
            raw[key(v)].append(v)
        for k, v in out.items():
            r = forecast[k]
            assert (
                all(v[s] == r[s] for s in ["p", "e", "width"])
                and r["stat"] == v["training"]
            )
            rows = raw[k]
            assert len(rows) == len({h["q"] for h in rows}) and all(
                any(t["kic"] == k[0] and t["q"] == h["q"] for t in test) for h in rows
            )

            def number(s):
                return sum(float(g[s]) for g in rows)

            n = sum(float(g["info"]) > 1.0e-19 for g in rows)
            pos = sum(min(float(g["c"]), float(g["r"])) > 0 for g in rows)
            assert n == int(v["nq"]) and pos == int(v["positive"])
            c, r0, info = map(number, ["c", "r", "info"])
            leave = min(
                min(c - float(g["c"]), r0 - float(g["r"]))
                / math.sqrt(max(info - float(g["info"]), 1.0e-25))
                for g in rows
            )
            stat = (
                min(min(c, r0) / math.sqrt(max(info, 1.0e-25)), leave + 1.6)
                if n >= 2
                else -1.0e6
            )
            assert abs(stat - float(v["stat"])) < 1.0e-4
            for a, b in [("depth", "pdc_num"), ("sap", "sap_num")]:
                assert math.isclose(
                    number(b) / max(number("weight"), 1.0e-25),
                    float(v[a]),
                    rel_tol=1.0e-6,
                    abs_tol=1.0e-5,
                )
            assert int(v["individual"]) <= int(v["ge"]) <= 131072
            a = min(1.0, 317 * (int(v["ge"]) + 1) / 131073)
            assert abs(float(v["adjusted"]) - a) < 1.0e-7
            ok = allowed(r) and n >= 2 and pos >= 0.75 * n and stat >= 4.0
            assert (ok and a <= 0.05) == bool(int(v["passed"]))
            total.append(
                dict(
                    mode=name,
                    kic=k[0],
                    sign=k[1],
                    rank=k[2],
                    p=v["p"],
                    training=v["training"],
                    held=v["stat"],
                    train_ok=int(allowed(r)),
                    ge=v["ge"],
                    adjusted=a,
                    triple=min(1.0, a * 3),
                    passed=int(ok and 3 * a <= 0.05),
                    nearest=x[k]["period_neighbor"],
                    overlap=x[k]["smaller_fraction"],
                )
            )
    if hold:
        with open("review" + suf + "all.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(total[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(total)
        for s in ("1", "-1"):
            rows = [v for v in total if v["sign"] == s and v["train_ok"]]
            rows.sort(key=lambda r: (-r["passed"], r["ge"], -float(r["held"])))
            print(s, "pass", sum(v["passed"] for v in rows), "best")
            for v in rows[:4]:
                print(
                    v["mode"],
                    v["kic"],
                    round(float(v["p"]), 6),
                    round(float(v["held"]), 2),
                    round(v["triple"], 4),
                )


if __name__ == "__main__":
    audit(int(sys.argv[1]), "--held" in sys.argv)
