"""Offline audit of the published predictions, their raw remeasurements and split."""

from collections import defaultdict
from pathlib import Path
import csv, gzip, hashlib, math, re, sys

base = Path(__file__).parent


def read(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def check(local):
    folder = Path() if local else base
    sample = read(base / "sample109.csv")
    train = {f: r["tic"] for r in sample for f in r["train"].split()}
    test = {f for r in sample for f in r["test"].split()}
    assert len(train) == 1228 and len(test) == 612 and not set(train) & test
    if local:
        assert not any((Path("compact109") / (name + ".npz")).exists() for name in test)
    ledger = read(folder / "trainfiles109.csv")
    assert len(ledger) == len(train)
    assert {r["file"]: r["tic"] for r in ledger} == train
    assert len({r["sha256"] for r in ledger}) == len(train)
    assert all(re.fullmatch("[a-f0-9]{64}", r["sha256"]) for r in ledger)
    assert all(int(r["sector"]) == int(r["file"].split("-")[1][1:]) for r in ledger)
    valid = {r["tic"] for r in sample}
    pred = read(folder / "predictions109.csv")
    paired = read(folder / "paired109.csv")
    assert len(pred) == len(paired) == 720
    assert pred == [{k: r[k] for k in pred[0]} for r in paired]
    old = read(base / "training175.csv")
    assert len(old) == 12
    for a, b in zip(old, pred[:12]):
        for k in a:
            assert abs(float(a[k]) - float(b[k])) < 1.0e-6
    assert {r["tic"] for r in pred} == valid
    source = folder / "training_events109.csv"
    packed = source.with_suffix(".csv.gz")
    if local:
        packed.write_bytes(gzip.compress(source.read_bytes(), mtime=0))
    by_id = defaultdict(list)
    with gzip.open(packed, "rt") as f:
        for r in csv.DictReader(f):
            by_id[r["tic"], r["sign"], r["rank"]].append(r)
    assert len(by_id) == len(pred)
    sec = {
        r["tic"]: {str(int(f.split("-")[1][1:])) for f in r["train"].split()}
        for r in sample
    }
    ids = set()
    prev = {}
    for q in paired:
        k = q["tic"]
        sign = int(q["sign"])
        rank = int(q["rank"])
        assert rank in range(1, 7) and sign in (-1, 1)
        assert (k, sign, rank) not in ids
        ids.add((k, sign, rank))
        p, e, d = [float(q[v]) for v in ("period", "epoch", "width")]
        assert 0.719999 < p < 25.001 and d in (0.04, 0.06, 0.09, 0.135, 0.2, 0.3)
        score = float(q["train_score"])
        assert 0 < score <= prev.get((k, sign), math.inf)
        prev[k, sign] = score
        a = by_id[k, q["sign"], q["rank"]]
        n = len(a)
        assert n == int(q["events"]) and n >= 8
        sectors = {v["sector"] for v in a}
        assert sectors <= sec[k] and len(sectors) == int(q["sectors"])
        assert (
            max(abs((float(r["btjd"]) - e + p / 2) % p - p / 2) for r in a)
            < 1 / 144 + 1.0e-6
        )
        for col, check_field in [("corr_z", "train_score"), ("raw_z", "raw_score")]:
            val = sum(float(v[col]) * sign for v in a) / math.sqrt(n)
            assert abs(val - float(q[check_field])) < 0.0003
    print(
        "cadences",
        sum(int(v["cadences"]) for v in ledger),
        "empty",
        sum(int(v["cadences"]) == 0 for v in ledger),
    )
    print("predictions", len(pred), "events", sum(map(len, by_id.values())))
    print(
        "sha256",
        hashlib.sha256((folder / "predictions109.csv").read_bytes()).hexdigest(),
    )
    for sign in ("1", "-1"):
        r = [v for v in paired if v["sign"] == sign and v["rank"] == "1"]
        for v in sorted(r, key=lambda v: -float(v["train_score"]))[:3]:
            print(
                sign,
                v["tic"],
                v["period"],
                round(float(v["train_score"]), 3),
                v["raw_score"],
                v["weakest_omit"],
            )
        print(
            "at least 6 in both",
            sum(min(float(v["train_score"]), float(v["raw_score"])) >= 6 for v in r),
        )


if __name__ == "__main__":
    check("--before-test" in sys.argv)
