"""Audit K2 clock predictions and eligibility before fetching comparison measurements."""

import csv, sys, gzip, math, re, hashlib, collections
from pathlib import Path
from statistics import median

root = Path(__file__).parent


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def compact():
    # Limit the public footprint of the event table. Preserve both event scores to six decimal places.
    with open("k2events.csv") as f, open("tempclock.csv", "w") as g:
        writer = csv.writer(g, lineterminator="\n")
        cols = [
            "epic",
            "sign",
            "rank",
            "campaign",
            "cycle",
            "center",
            "corrected_z",
            "pointing_z",
        ]
        writer.writerow(cols)
        for v in csv.DictReader(f):
            writer.writerow(
                [
                    v[k]
                    if k not in ("center", "corrected_z", "pointing_z")
                    else format(float(v[k]), ".6f")
                    for k in cols
                ]
            )
    dest = Path("k2clock.csv.gz")
    dest.write_bytes(gzip.compress(Path("tempclock.csv").read_bytes(), mtime=0))
    Path("tempclock.csv").unlink()


def audit(local):
    folder = Path() if local else root
    hosts = read(root / "twohosts.csv")
    requested = {(r["epic"], c) for r in hosts for c in r["campaigns"].split()}
    tess = {f for r in hosts for f in r["tess"].split()}
    cross = {v["epic"]: v["tic"] for v in hosts}
    if local:
        assert not any((Path("compact109") / (f + ".npz")).exists() for f in tess)
        compact()
    files = read(folder / "twofiles.csv")
    known = read(folder / "controlsk2.csv")
    coverage = read(folder / "k2coverage.csv")
    pred = read(folder / "k2predictions.csv")
    assert {(r["epic"], r["campaign"]) for r in files} == requested
    assert len({r["sha256"] for r in files}) == len(files) == 284
    assert all(re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in files)
    assert {(r["epic"], r["campaign"]) for r in coverage} == requested
    assert all(
        float(r["separation_arcsec"]) <= 8 or int(r["kept"]) == 0 for r in coverage
    )
    events = collections.defaultdict(list)
    with gzip.open(folder / "k2clock.csv.gz", "rt") as src:
        for v in csv.DictReader(src):
            events[v["epic"], v["sign"], v["rank"]].append(v)
    assert len(events) == len(pred)
    seen = collections.defaultdict(list)
    early = {(v["epic"], v["sign"]): v for v in read(root / "roll31.csv")}
    assert len(early) == 62
    for q in pred:
        k, s, j = q["epic"], q["sign"], q["rank"]
        assert cross[k] == q["tic"] and s in ("-1", "1")
        period, epoch, score = [float(q[m]) for m in ("period", "epoch", "k2_score")]
        assert 0.81999 < period <= 22.001 and score > 0
        group = seen[k, s]
        assert int(j) == len(group) + 1 and len(group) < 8
        assert all(
            abs(period / p - 1) >= 0.001 - 1e-10 and prev >= score for p, prev in group
        )
        group.append((period, score))
        if j == "1" and (k, s) in early:
            r = early.pop((k, s))
            assert abs(float(r["period"]) - period) < 1.0e-8
            assert abs(float(r["score"]) - score) < 2.0e-5
        ev = events[k, s, j]
        assert len(ev) == int(q["cycles"]) >= 6
        assert len({v["cycle"] for v in ev}) == len(ev)
        bycamp = collections.defaultdict(list)
        for v in ev:
            assert (k, v["campaign"]) in requested
            assert (
                abs(epoch + period * int(v["cycle"]) - float(v["center"]))
                < 1 / 192 + 0.000001
            )
            bycamp[v["campaign"]].append(
                int(s) * (float(v["corrected_z"]) + float(v["pointing_z"])) / 2
            )
        assert (
            sum(
                len(a) >= 2 and sum(a) / math.sqrt(len(a)) > 1.25 - 1e-5
                for a in bycamp.values()
            )
            >= 2
        )
        assert abs(sum(map(sum, bycamp.values())) / math.sqrt(len(ev)) - score) < 4.0e-5
    assert not early
    print(
        "fields",
        len(set(v["epic"] for v in pred)),
        "predictions",
        len(pred),
        "events",
        sum(map(len, events.values())),
    )
    print(
        "cadences",
        sum(int(r["good"]) for r in files),
        "used",
        sum(int(r["kept"]) for r in coverage),
        "max separation",
        max(float(r["separation_arcsec"]) for r in coverage),
    )
    print(
        "control count",
        len(known),
        "period/any/overlap/any",
        *(
            sum(int(r[k]) for r in known)
            for k in ("first_period", "any_period", "first_overlap", "any_overlap")
        ),
    )
    for j in ["1", "-1"]:
        a = [r for r in pred if r["rank"] == "1" and r["sign"] == j]
        print(
            "sign",
            j,
            len(a),
            "median",
            median(float(x["k2_score"]) for x in a),
            "strong",
            sum(float(x["k2_score"]) >= 8 for x in a),
        )
    print(
        "sha256",
        hashlib.sha256((folder / "k2predictions.csv").read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    audit("--before-test" in sys.argv)
