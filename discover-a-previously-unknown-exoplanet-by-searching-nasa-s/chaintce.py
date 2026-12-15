"""Compare the forecast windows with four releases of the Kepler pipeline."""

from beattce import fetch, read, write, defaultdict, sys
from chaincheck import key
import csv, gzip
import numpy as np


def compare():
    items = defaultdict(list)
    for q in read("chaintce.csv"):
        items[q["kic"]].append(q)
    windows = defaultdict(list)
    with gzip.open("chainwindows.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            windows[key(r)].append(float(r["t"]))
    out = []
    for r in read("chainclocks.csv"):
        t = np.array(windows[key(r)])
        assert len(t) == int(r["n"])
        match = []
        for q in items[r["kic"]]:
            p, e, h = [float(q[k]) for k in ("period", "epoch", "hours")]
            if not min(p, h) > 0:
                continue
            hits = int(
                sum(
                    abs((t - e + p / 2) % p - p / 2) <= (float(r["width"]) + h / 24) / 2
                )
            )
            match.append((hits, -abs(float(r["period"]) / p - 1), q))
        if match:
            best = max(match, key=lambda v: v[:2])
            n, _, q = best
            frac = n / len(t)
            near = min(
                abs(float(v[2]["period"]) / float(r["period"]) - 1) for v in match
            )
        else:
            n = 0
            frac = 0
            q = {}
            near = ""
        out.append(
            dict(
                kic=r["kic"],
                slot=r["slot"],
                band=r["band"],
                sign=r["sign"],
                score=r["score"],
                p=r["period"],
                windows=len(t),
                hits=n,
                fraction=frac,
                closest_period_diff=near,
                table=q.get("table", ""),
                entry=q.get("n", ""),
                matched_period=q.get("period", ""),
                epoch=q.get("epoch", ""),
            )
        )
    write("chainoverlap.csv", out)
    print("targets", len(items), "pipeline rows", len(read("chaintce.csv")))
    for sign in ["1", "-1"]:
        z = [v for v in out if v["sign"] == sign]
        print(
            sign,
            len(z),
            "overlap >= 50%",
            sum(v["fraction"] >= 0.5 for v in z),
            "within .1%",
            sum(
                v["closest_period_diff"] != "" and v["closest_period_diff"] < 0.001
                for v in z
            ),
        )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch("chainstars.csv", "chaintce.csv", "chain_")
    compare()
