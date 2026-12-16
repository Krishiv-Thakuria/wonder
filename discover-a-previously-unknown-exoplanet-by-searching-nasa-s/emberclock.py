"""Keep all original predictions and add timing solutions for strong, distinct events."""

import sys

from emberrun import selected
from embertime import read, recentre, retrieve, write


def forecasts(rows):
    out = []
    last = None
    for r in rows:
        if not selected(r):
            continue
        if last != r["file"]:
            t, y, _, sha = retrieve(r["file"], save="--stream" not in sys.argv)
            last = r["file"]
        assert r["sha"] == sha
        out.append(dict(**r, method="original", centers=0, scatter=-1.0))
        q = recentre(t, y, r)
        if q is not None:
            updated = dict(r, **q)
            out.append(dict(**updated, method="centers"))
    return out


def run(band):
    plan = {r["tic"]: r for r in read("emberplan.csv") if r["band"] == band}
    rows = read(f"ember_{band}.csv")
    assert {r["tic"] for r in rows} == set(plan)
    assert all(plan[r["tic"]]["search"] == r["file"] for r in rows)
    out = forecasts(rows)
    if out:
        write(f"emberlocked_{band}.csv", out)
    print(
        len(out),
        "predictions including",
        sum(v["method"] == "centers" for v in out),
        "extra clocks",
    )


if __name__ == "__main__":
    run(sys.argv[1])
