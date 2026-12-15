"""Quantify timing coincidences with the hidden positive controls, using only training data."""

from planescan import read, write, np
from planeeval import key
from collections import defaultdict
from fractions import Fraction
import sys


def join(pred, events):
    by = defaultdict(list)
    for r in events:
        by[key(r)].append(r)
    out = []
    for r in pred:
        rows = by[key(r)]
        assert len(rows) == int(r["windows"]) == int(r["n"])
        p, e, h = map(float, [r["catalog_p"], r["catalog_epoch"], r["catalog_hours"]])
        ratio = float(r["period"]) / p
        fr = Fraction(ratio).limit_denominator(10)
        close = abs(float(fr) / ratio - 1) < 0.002 and fr.numerator <= 10
        t = np.array([float(q["time"]) for q in rows])
        depth = np.array([float(q["depth_pdc"]) for q in rows])
        offset = abs((t - e + p / 2) % p - p / 2)
        hit = offset <= h / 48
        category = "other"
        if close and fr == 1 and np.mean(hit) >= 0.8:
            category = "exact"
        elif close and fr != 1 and sum(hit) >= 3:
            category = "alias"
        out.append(
            dict(
                tic=r["tic"],
                target=r["target"],
                sign=r["sign"],
                rank=r["rank"],
                period=r["period"],
                known=p,
                ratio=str(fr) if close else "",
                n=len(rows),
                coincident=int(sum(hit)),
                same_depth=np.median(depth[hit]) if hit.any() else "",
                other_depth=np.median(depth[~hit]) if not hit.all() else "",
                kind=category,
            )
        )
    return out


def report(z):
    hosts = {v["tic"] for v in z}
    for which in ["exact", "alias", "other"]:
        print(
            which,
            sum(
                r["sign"] == "1" and r["rank"] == "1" and r["kind"] == which for r in z
            ),
            "of",
            len(hosts),
            "top dips",
        )
    for v in z:
        if v["sign"] == "1" and v["rank"] == "1" and v["kind"] != "other":
            print(
                v["target"],
                v["ratio"],
                v["coincident"],
                v["n"],
                *[
                    round(float(v[k])) if v[k] != "" else "-"
                    for k in ["same_depth", "other_depth"]
                ],
            )


if __name__ == "__main__":
    if "--pilot" in sys.argv:
        z = join(read("planepilot.csv"), read("planepilotevents.csv"))
    else:
        z = join(read("planecontroltrain.csv"), read("planecontroltrainevents.csv"))
        write("planematch.csv", z)
    report(z)
