"""Find trial periods and phases explained by earlier threshold crossings on the same TIC."""

from pathlib import Path
from collections import defaultdict, Counter
import csv, sys, math
from measure import write

base = Path(__file__).parent


def read(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def close(r, q):
    p, t, d = [float(r[k]) for k in ("period", "epoch", "width")]
    try:
        per, epoch, h = [float(q[k]) for k in ("period", "epoch", "hours")]
    except (ValueError, TypeError):
        return
    if not (per > 0 and 0 < h < 24 * per and 1000 < epoch < 5000):
        return
    # Predict over a shared long time range even if the pipeline report was on few sectors.
    # A return requires that every j-th predicted center of some residue class can overlap
    # a crossing at each endpoint, with a small amount of drift in between.
    margin = min(0.15 * per, 0.5 * (d + h / 24))
    for j in range(1, 5):
        i = round(p * j / per)
        if i < 1 or i > 16 or math.gcd(i, j) != 1:
            continue
        mismatch = p * j - per * i
        if abs(mismatch) * 2780 / (p * j) > 2.1 * margin:
            continue
        poss = []
        for k in range(j):
            first = math.ceil((1300 - t - k * p) / (p * j))
            last = math.floor((4080 - t - k * p) / (p * j))
            x = t + (k + first * j) * p
            dt = (x - epoch + per / 2) % per - per / 2
            end = dt + (last - first) * mismatch
            ratio = max(abs(dt), abs(end)) / margin
            if ratio <= 1:
                poss.append((ratio, k, dt, end))
        if not poss:
            continue
        ratio, k, dt, end = min(poss)
        return dict(
            trial_over_tce=f"{i}/{j}",
            residue=k,
            coincident_fraction=1 / j,
            tce_period=per,
            tce_epoch=epoch,
            tce_hours=h,
            start_diff_hours=dt * 24,
            end_diff_hours=end * 24,
            margin_hours=margin * 24,
            relative_error=ratio,
            file=q["file"],
            id=q["id"],
        )


def run(rows, tag):
    candidates = defaultdict(list)
    for v in read(base / "triggers109.csv"):
        candidates[v["tic"]].append(v)
    allrows = []
    for r in rows:
        poss = [a for v in candidates[r["tic"]] if (a := close(r, v)) is not None]
        if not poss:
            continue
        best = min(poss, key=lambda a: (-a["coincident_fraction"], a["relative_error"]))
        allrows.append(
            dict(
                tic=r["tic"],
                sign=r["sign"],
                rank=r["rank"],
                period=r["period"],
                epoch=r["epoch"],
                width=r["width"],
                strength=r.get("train_score", r.get("score")),
                reports=len(poss),
                **best,
            )
        )
    print("input", len(rows), "matches", len(allrows))
    if allrows:
        write("aliases" + tag + ".csv", allrows)
    for j in ("1", "-1"):
        sub = [r for r in allrows if r["sign"] == j]
        print(
            j,
            Counter(r["coincident_fraction"] for r in sub),
            "full",
            Counter(r["tic"] for r in sub if r["coincident_fraction"] == 1),
        )
        for r in sorted(sub, key=lambda r: -float(r["strength"]))[:3]:
            print(
                r["tic"], r["rank"], r["period"], r["trial_over_tce"], r["tce_period"]
            )


if __name__ == "__main__":
    if sys.argv[1] == "84":
        run(read(base / "broadgrid.csv") + read(base / "grid54.csv"), "84")
    elif sys.argv[1] == "175":
        run(read(base / "training175.csv"), "175")
    elif sys.argv[1] == "109":
        run(read(base / "predictions109.csv"), "109")
