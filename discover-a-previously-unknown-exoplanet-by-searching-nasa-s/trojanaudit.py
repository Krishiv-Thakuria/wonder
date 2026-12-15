"""Independent checks on schedules, reported scores and all paired reference draws."""

import csv, hashlib
from collections import defaultdict, Counter
import numpy as np
from pathlib import Path


def read(name):
    with open("trojan" + name + ".csv") as f:
        return list(csv.DictReader(f))


def verify():
    assert (
        hashlib.sha256(Path("trojanplan.csv").read_bytes()).hexdigest()
        == "38486b9b0f263e35580fb0d0a384526703c681bddf214ae992b71cf1b8961157"
    )
    plan = {v["id"]: v for v in read("plan")}
    mask = {v["pl_name"]: v for v in read("masks")}
    slots = {(v["id"], v["file_key"], v["cycle"]): v for v in read("slots")}
    for r in plan.values():
        h = mask[r["planet"]]
        p = float(h["pl_orbper"])
        e = float(h["pl_tranmid"]) - 2457000
        assert h["tic"] == r["tic"] and int(r["side"]) in (-1, 1)
        np.testing.assert_allclose(
            [float(r[k]) for k in ("period", "epoch", "width")],
            [p, e + int(r["side"]) * p / 6, 0.70 * float(h["pl_trandur"]) / 24],
            rtol=0,
            atol=1e-9,
        )
    allowed = set()
    for m, which, key in (("cheops", "visits", "file_key"), ("tess", "tess", "name")):
        got = read("files_" + m)
        expect = {(r["tic"], r[key]) for r in read(which)}
        assert len(got) == len(set(r["sha"] for r in got)) == len(expect)
        assert {(v["tic"], v["name"]) for v in got} == expect
        allowed |= {(m, k, n) for k, n in expect}
        print(m, len(got), "files", sum(int(v["clean"]) for v in got), "clean")
    g = defaultdict(list)
    for v in read("events"):
        r = plan[v["id"]]
        m = v["mission"]
        t = float(v["mid"])
        assert (m, r["tic"], v["file_key"]) in allowed
        mid = float(r["epoch"]) + int(v["cycle"]) * float(r["period"])
        assert abs(mid - t) < 0.5 / 720 + 1e-9
        if m == "cheops":
            assert (
                abs(float(slots[v["id"], v["file_key"], v["cycle"]]["mid"]) - t) < 1e-8
            )
        g[v["id"], m].append(v)
    draws = []
    for i in range(1, 7):
        with np.load(f"trojandraws_{i}.npz") as a:
            draws.extend(a["z"])
    assert np.shape(draws) == (34, 8192, 4)
    result = read("test")
    assert len(result) == 68 and {(r["id"], r["sign"]) for r in result} == {
        (k, s) for k in plan for s in ("1", "-1")
    }
    zero = np.full(8192, -np.inf)
    for r in result:
        key = r["id"]
        assert all(r[k] == v for k, v in plan[key].items())
        sign = int(r["sign"])
        sims = draws[int(key) - 1] * sign
        basic = True
        scores = []
        for j, (m, prefix) in enumerate([("cheops", "ch_"), ("tess", "ts_")]):
            rows = g[key, m]
            n = len(rows)
            f = len(set(v["file_key"] for v in rows))
            assert n == len(set(v["cycle"] for v in rows))
            if m == "cheops":
                assert n == f
            z = (
                np.array([[float(v[k]) for k in ("z1", "z2")] for v in rows]).reshape(
                    n, 2
                )
                * sign
            )
            assert (abs(z) <= 5).all()
            pos = int(np.sum((z > 0).all(axis=1)))
            s = z.sum(0) / np.sqrt(max(n, 1))
            omit = (
                np.min(np.sort(z, axis=0)[:-1].sum(0)) / np.sqrt(n - 1) if n >= 2 else 0
            )
            ge = int(sum((sims[:, 2 * j : 2 * j + 2] >= min(s)).all(axis=1)))
            np.testing.assert_allclose(
                [n, f, pos, *s, min(s), omit, ge],
                [
                    float(r[prefix + k])
                    for k in ("n", "files", "positive", "a", "b", "weak", "omit", "ge")
                ],
                atol=1e-9,
            )
            scores.append(min(s))
            basic &= pos >= 3 and f >= 2 and min(s) >= 2 and omit >= 1
        joint = min(scores)
        length = np.linalg.norm(np.maximum(scores, 0))
        basic &= length >= 4
        null = sims.min(axis=1)
        assert int(r["own"]) == sum(null >= joint) and int(r["basic"]) == basic
        assert np.isclose(float(r["magnitude"]), length) and np.isclose(
            joint, float(r["joint"])
        )
        zero = np.maximum(zero, null)
    np.testing.assert_allclose(
        zero, [float(v["maximum"]) for v in read("max")], atol=1e-10
    )
    for r in result:
        ge = int(sum(zero >= float(r["joint"])))
        assert ge == int(r["higher"]) and int(r["passed"]) == (
            ge <= 408 and int(r["basic"])
        )
    print("events", Counter(v["mission"] for v in read("events")))
    print(
        "coverage both",
        sum(
            int(v["ch_n"]) >= 3 and int(v["ts_n"]) >= 3 and int(v["ts_files"]) >= 2
            for v in result
            if v["sign"] == "1"
        ),
    )
    print("critical", sorted(zero)[-409])
    for sign in ["1", "-1"]:
        rows = sorted(
            [v for v in result if v["sign"] == sign], key=lambda v: -float(v["joint"])
        )
        print(
            "sign",
            sign,
            "basic",
            sum(int(v["basic"]) for v in rows),
            "pass",
            sum(int(v["passed"]) for v in rows),
        )
        for r in rows[:4]:
            print(
                r["id"],
                r["planet"],
                r["side"],
                r["ch_n"],
                r["ts_n"],
                round(float(r["ch_weak"]), 3),
                round(float(r["ts_weak"]), 3),
                r["higher"],
            )


if __name__ == "__main__":
    verify()
