"""Reconstruct signed diagnostics from recorded windows and check the withheld-sector rule."""

import csv
import gzip
import sys
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from choose109 import sector
from planeeval import columns, draws, fields, key, np, read, tick


def packed(prefix):
    path = Path(prefix + "events.csv")
    archive = path.with_suffix(".csv.gz")
    if "--pack" in sys.argv:
        archive.write_bytes(gzip.compress(path.read_bytes(), compresslevel=7, mtime=0))
    if archive.exists():
        if path.exists():
            assert gzip.decompress(archive.read_bytes()) == path.read_bytes()
        with gzip.open(archive, "rt") as f:
            return list(csv.DictReader(f))
    return read(path)


def index(rows):
    d = {key(r): r for r in rows}
    assert len(d) == len(rows)
    return d


def audit(tag, part, pilot=False):
    training = part == "train"
    assert training or not tag
    prefix = "plane" + tag + part
    pred = "plane" + (tag or "pred") + ".csv"
    table = index(read(pred))
    res = index(read(prefix + ".csv"))
    assert table.keys() == res.keys()
    hosts = {r["tic"]: r for r in fields()}
    manifest = read("planefiles_" + part + ".csv")
    if not pilot:
        names = [s for v in hosts.values() for s in v[part].split()]
        assert names == [r["name"] for r in manifest]
        assert len(table) == (348 if tag else 360)
        assert len(names) == (525 if training else 265)
        assert all(len(r["sha"]) == 64 and int(r["n"]) > 0 for r in manifest)
        assert (
            sha256(Path("planestars.csv").read_bytes()).hexdigest()
            == "9f1155308c38b86b7912eb8829dba22fa465a06971ad119668f6a95eae482844"
        )
        if not tag:
            assert (
                sha256(Path(pred).read_bytes()).hexdigest()
                == Path("planesha.txt").read_text().strip()
            )
    sectors = {k: {sector(s) for s in v[part].split()} for k, v in hosts.items()}
    tail = defaultdict(list)
    if not training:
        for r in read(prefix + "tail.csv"):
            vals = tail[r["tic"]]
            assert int(r["rank"]) == len(vals) + 1
            vals.append(float(r["maximum"]))
        assert set(tail) == set(hosts)
        assert all(len(z) == 60 and z == sorted(z, reverse=True) for z in tail.values())
    events = defaultdict(list)
    for e in packed(prefix):
        assert key(e) in table
        events[key(e)].append(e)
    for k, r in res.items():
        assert all(r[u] == a for u, a in table[k].items())
        group = events[k]
        n = len(group)
        times = np.array([float(e["time"]) for e in group])
        ss = np.array([int(e["sector"]) for e in group])
        assert set(ss) <= sectors[k[0]] and len(set(ss)) == int(r["sectors"])
        assert n == int(r["windows"])
        epoch, p = float(r["epoch"]), float(r["period"])
        cycle = np.rint((times - epoch) / p)
        assert len(set(cycle)) == n
        assert np.all(abs(times - epoch - cycle * p) <= tick / 2 + 1e-8)
        y = np.array([[float(e[c]) for c in columns] for e in group]).reshape(-1, 4)
        assert np.all(abs(y) <= 4.5)
        scores = y.sum(0) / np.sqrt(max(n, 1))
        np.testing.assert_allclose(scores, [float(r[c]) for c in columns], atol=1.0e-8)
        weak = min(scores[:2])
        ok = (y[:, :2] > 0).all(1)
        q = len(set(ss[ok]))
        assert q == int(r["positive_sectors"]) and int(ok.sum()) == int(r["positive"])
        omit = min(
            y[ss != s, :2].sum(0).min() / np.sqrt(max(1, np.count_nonzero(ss != s)))
            for s in sectors[k[0]]
        )
        # A sector with no usable profile can only add the original score to this minimum.
        assert abs(min(float(r["omit"]), weak) - min(omit, weak)) < 1.0e-8
        assert abs(weak - float(r["weak"])) < 1.0e-8
        if training:
            assert (
                int(r["n"]) == n and abs(scores[:2].mean() - float(r["score"])) < 2e-4
            )
        else:
            ge = int(r["field_ge"])
            assert 0 <= int(r["own"]) <= ge <= draws
            assert min(ge, 60) == sum(x >= weak for x in tail[k[0]])
            basic = (
                q >= 2
                and sum(ok) >= 3
                and n >= 4
                and weak >= 3.5
                and omit >= 2
                and min(scores[2:]) >= 2
            )
            assert int(r["basic"]) == int(basic)
            assert int(r["passed"]) == int(
                basic and 30 * (ge + 1) <= 0.05 * (draws + 1)
            )
    print(
        prefix,
        len(table),
        "orbits",
        sum(map(len, events.values())),
        "windows",
        sum(int(x["n"]) for x in manifest),
        "cadences",
    )
    for sign in (1, -1):
        candidates = [r for k, r in res.items() if k[1] == sign]
        lead = max(candidates, key=lambda r: float(r["weak"]))
        print(
            sign,
            lead["tic"],
            lead["period"],
            round(float(lead["weak"]), 3),
            sum(int(v.get("basic", 0)) for v in candidates),
            sum(int(v.get("passed", 0)) for v in candidates),
        )


if __name__ == "__main__":
    pilot = "--pilot" in sys.argv
    audit("", "train", pilot)
    audit("control", "train", pilot)
    if "--test" in sys.argv:
        audit("", "test", pilot)
