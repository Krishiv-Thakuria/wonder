"""What fraction of each TESS training score comes from windows overlapping a TCE?"""

from checkback import read, gzip, csv, key, Path
from collections import defaultdict
from measure import write
import sys, math, re


def indices(rows):
    out = defaultdict(list)
    for v in rows:
        out[key(v)].append(v)
    return out


def reports(rows):
    out = defaultdict(list)
    for v in rows:
        try:
            p, t, d, s = [float(v[k]) for k in ("period", "epoch", "hours", "snr")]
        except ValueError:
            continue
        if not (p > 0 and 1000 < t < 5000 and 0 < d < 12 * p and s > 0):
            continue
        low, high = [int(x) for x in re.search(r"-s(\d+)-s(\d+)_", v["file"]).groups()]
        out[v["tic"]].append((v, p, t, d / 24, s, low, high))
    return out


def test(predictions, events, pipeline, output):
    by = indices(events)
    tces = reports(pipeline)
    matches = []
    for v in predictions:
        ev = by[key(v)]
        total = sum(float(r["combined_z"]) for r in ev)
        ok = []
        for info, p, e, d, s, lo, hi in tces[v["tic"]]:
            clip = 0.5 * (d + float(v["width"]))
            # Use only reports covering the observed sector, and reject very high duty fractions.
            if 2 * clip > 0.4 * p:
                continue
            inc = [
                r
                for r in ev
                if lo <= int(r["sector"]) <= hi
                and abs((float(r["center"]) - e + p / 2) % p - p / 2) < clip
            ]
            if len(inc) < 3 or len(set(r["sector"] for r in inc)) < 2:
                continue
            score = sum(float(r["combined_z"]) for r in inc)
            ok.append((score, s, info, inc))
        if not ok:
            continue
        score, s, info, inc = max(ok, key=lambda r: r[:2])
        remain = len(ev) - len(inc)
        matches.append(
            dict(
                epic=v["epic"],
                tic=v["tic"],
                sign=v["sign"],
                rank=v["rank"],
                period=v["period"],
                score=v["score"],
                windows=len(ev),
                hits=len(inc),
                frac=score / total,
                rest=(total - score) / math.sqrt(remain) if remain else "",
                tce_p=info["period"],
                tce_t=info["epoch"],
                tce_h=info["hours"],
                id=info["id"],
                file=info["file"],
            )
        )
    if matches:
        write(output, matches)
    for sign in ("1", "-1"):
        a = [v for v in matches if v["sign"] == sign and v["frac"] >= 0.5]
        print(
            "sign",
            sign,
            "half or more",
            len(a),
            "fields",
            len({v["tic"] for v in a}),
            "rank one",
            [
                (
                    v["epic"],
                    round(float(v["period"]), 4),
                    v["hits"],
                    round(v["frac"], 3),
                )
                for v in a
                if v["rank"] == "1"
            ][:8],
        )


if __name__ == "__main__":
    if "--partial" in sys.argv:
        dirs = [
            p.parent
            for p in sorted(Path("backscan").glob("*/pred.csv"))
            if (p.parent / "count.txt").exists()
        ]
        pred = [v for p in dirs for v in read(p / "pred.csv")]
        events = [v for p in dirs for v in read(p / "ev.csv")]
    else:
        pred = read("backpred.csv")
        with gzip.open("backwindows.csv.gz", "rt") as f:
            events = list(csv.DictReader(f))
    test(pred, events, read("backcrossings.csv"), "backoverlap.csv")
