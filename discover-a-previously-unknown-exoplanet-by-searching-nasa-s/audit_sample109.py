"""Check for duplicates and split changes without any telescope data or dependencies."""

import csv
from pathlib import Path
from collections import Counter


def audit():
    p = Path(__file__).parent
    rows = list(csv.DictReader((p / "sample109.csv").open()))
    assert len(rows) == len({r["tic"] for r in rows}) == 60
    seen = set()
    excluded = {
        r.split()[0]
        for name in ("batch.tsv", "hosts.txt", "additional.tsv")
        for r in (p / name).read_text().splitlines()
        if r.strip()
    }
    counts = Counter()
    for r in rows:
        assert r["tic"] not in excluded
        a, b = r["train"].split(), r["test"].split()
        both = sorted(a + b)
        assert both[1::3] == b and [f for f in both if f not in b] == a
        assert len(both) == len(set(both)) == int(r["n"])
        assert not seen.intersection(both)
        seen.update(both)
        assert {str(int(k.split("-")[2])) for k in both} == {r["tic"]}
        s = [int(k.split("-")[1][1:]) for k in both]
        assert s == sorted(set(s)) and len(s) >= 10 and s[-1] - s[0] >= 24
        counts.update(train=len(a), test=len(b))
    print(len(rows), "fields", len(seen), "distinct files", dict(counts))


if __name__ == "__main__":
    audit()
