"""Rebuild rankings and audit both parts of every circumbinary forecast from compact tables."""

import sys, hashlib
from pathlib import Path
from collections import defaultdict
from cbscan import read, select, np
from cbflux import leg


def key(r):
    return (r["kic"], r["sign"], int(r["rank"]))


def unique(rows):
    index = {key(x): x for x in rows}
    assert len(index) == len(rows)
    return index


def check(r, ev, train):
    col = "" if train else "held_"
    n = len(ev)
    assert n == int(r[col + "n"])
    assert len({e["cycle"] for e in ev}) == n
    assert len(set(e["q"] for e in ev)) == int(r[col + "nq"])
    for e in ev:
        assert e["part"] == leg(int(e["q"])) == ("train" if train else "test")
        m = float(r["epoch"]) + float(r["period"]) * int(e["cycle"])
        assert abs(m - float(e["projected"])) <= 0.01000001
    a = np.array([[float(e[k]) for k in ("pdc", "sap")] for e in ev]).reshape((-1, 2))
    assert np.all(abs(a) <= 5.0)
    good = a.min(1) > 0
    assert int(sum(good)) == int(r[col + "positive"])
    score = a.sum(0) / np.sqrt(max(1, n))
    omit = (a.sum(0) - a.max(0)).min() / np.sqrt(n - 1) if n > 1 else 0.0
    assert abs(float(r[col + "score"]) - score.min()) < 1.0e-7
    assert abs(float(r[col + "omit"]) - omit) < 1.0e-7
    if train:
        return
    nq = len({e["q"] for e, ok in zip(ev, good) if ok})
    assert nq == int(r["held_positive_q"])
    assert np.allclose(score, [float(r["held_pdc"]), float(r["held_sap"])])
    assert int(r["basic"]) == int(
        sum(good) >= 3 and nq >= 2 and score.min() >= 3.5 and omit >= 2.0
    )


def run():
    control = "--controls" in sys.argv
    phase = "--phase" in sys.argv
    tag = ("phase" if phase else "cb") + ("control" if control else "")
    fields = read("cbcontrols.csv" if control else "cbstars.csv")
    fixed = read(tag + "pred.csv")
    selected = select(fields, read(tag + "grid.csv"))
    assert [{k: str(v) for k, v in r.items()} for r in selected] == fixed
    sha = hashlib.sha256(Path(tag + "pred.csv").read_bytes()).hexdigest()
    if not control:
        assert sha == Path(tag + "sha.txt").read_text().strip()
    print("predictions", len(fixed), "fields", len(set(r["kic"] for r in fixed)), sha)
    rows = unique(fixed)
    for part in ["train", "test"]:
        if part == "test":
            if "--train" in sys.argv:
                return
            held = unique(read(tag + "test.csv"))
            assert rows.keys() == held.keys()
            assert all(
                all(held[k][c] == v for c, v in r.items()) for k, r in rows.items()
            )
            rows = held
        ev = defaultdict(list)
        for r in read(tag + part + "events.csv"):
            assert key(r) in rows
            ev[key(r)].append(r)
        print(part, sum(map(len, ev.values())))
        for k, r in rows.items():
            check(r, ev[k], part == "train")
    ref = read(tag + "max.csv")
    assert [int(v["id"]) for v in ref] == list(range(1, 8193))
    values = {
        s: np.maximum(
            *[np.array([float(r[s + "_" + k]) for r in ref]) for k in ["dip", "rise"]]
        )
        for s in ["first", "all"]
    }
    assert (values["first"] <= values["all"]).all()
    for r in rows.values():
        for s in ["first", "all"]:
            applies = s == "all" or int(r["rank"]) == 1
            n = int(sum(values[s] >= float(r["held_score"])))
            assert r[s + "_ge"] == (str(n) if applies else "")
            assert not applies or 0 <= int(r["own"]) <= n
            assert int(r[s + "_pass"]) == int(applies and n <= 408 and int(r["basic"]))
    for sign in ["1", "-1"]:
        group = [r for r in rows.values() if r["sign"] == sign]
        print(
            sign,
            len(group),
            "basic, first, all",
            *[
                sum(int(r[k]) for r in group)
                for k in ("basic", "first_pass", "all_pass")
            ],
        )


if __name__ == "__main__":
    run()
