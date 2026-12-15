"""Find large contributions from a previous TCE even if concentrated in just one sector."""

from crossback import read, reports, key, indices, write, Path, csv, gzip, sys
import math


def overlap(v, ev, pipeline):
    total = sum(float(w["combined_z"]) for w in ev)
    best = None
    for item, p, e, d, s, a, b in pipeline[v["tic"]]:
        width = 0.5 * (d + float(v["width"]))
        if width * 2 > 0.4 * p:
            continue
        inc = [
            r
            for r in ev
            if a <= int(r["sector"]) <= b
            and abs((float(r["center"]) - e + p / 2) % p - p / 2) <= width
        ]
        if len(inc) < 3:
            continue
        score = sum(float(w["combined_z"]) for w in inc)
        if best is not None and best["fraction"] >= score / total:
            continue
        n = len(ev) - len(inc)
        best = dict(
            epic=v["epic"],
            tic=v["tic"],
            sign=v["sign"],
            rank=v["rank"],
            trial=v["period"],
            score=v["score"],
            n=len(ev),
            hits=len(inc),
            sectors=" ".join(sorted({r["sector"] for r in inc})),
            fraction=score / total,
            remainder=(total - score) / math.sqrt(n) if n else "",
            id=item["id"],
            file=item["file"],
            tce_p=p,
            tce_t=e,
            tce_duration=d,
        )
    return best


def run():
    if "--partial" in sys.argv:
        files = [
            p.parent
            for p in Path("backscan").glob("*/pred.csv")
            if (p.parent / "count.txt").exists()
        ]
        trials = [v for p in files for v in read(p / "pred.csv")]
        by = indices([v for p in files for v in read(p / "ev.csv")])
    else:
        trials = read("backpred.csv")
        with gzip.open("backwindows.csv.gz", "rt") as f:
            by = indices(csv.DictReader(f))
    pipeline = reports(read("backcrossings.csv"))
    matches = []
    for v in trials:
        entry = overlap(v, by[key(v)], pipeline)
        if entry:
            matches.append(entry)
    write("backdominant.csv", matches)
    rows = {key(r): r for r in matches}
    for sign in ("1", "-1"):
        z = [v for v in matches if v["sign"] == sign and v["fraction"] >= 0.5]
        print(
            "sign",
            sign,
            ">= half",
            len(z),
            "fields",
            len({v["epic"] for v in z}),
            "leaders",
            sum(v["rank"] == "1" for v in z),
        )
        top = [v for v in trials if v["rank"] == "1" and v["sign"] == sign]
        for t in sorted(top, key=lambda v: -float(v["score"]))[:6]:
            x = rows.get(key(t), {})
            print(
                t["epic"],
                round(float(t["period"]), 5),
                round(float(t["score"]), 2),
                t["cycles"],
                x.get("hits", 0),
                round(x.get("fraction", 0), 3),
                x.get("sectors", ""),
            )


if __name__ == "__main__":
    run()
