"""Recheck the leading dim and bright predictions on unbinned local observations."""

from motion import np, measure, loadfile
from pathlib import Path
from measure import write
import csv, sys

base = Path(__file__).parent
old = (base / "oldfiles.txt").read_text().splitlines()


def check(row):
    k, _, _, names = row.split()
    f = Path("joint") / (k + ".csv")
    if not f.exists():
        return []
    predictions = list(csv.DictReader(f.open()))
    out = []
    for sign in (1, -1):
        rows = [
            r for r in predictions if float(r["sign"]) == sign and int(r["held_n"]) >= 2
        ]
        if not rows:
            continue
        r = max(rows, key=lambda r: float(r["rank"]) + float(r["held_z"]))
        if float(r["held_z"]) < 1 or float(r["rank"]) < 3.5:
            continue
        out.append(dict(tic=k, **{a: float(b) for a, b in r.items() if a != "tic"}))
    if not out:
        return []
    names = [
        str(Path("prior") / n) for n in old if int(n.split("-")[2]) == int(k)
    ] + sorted(names.split(","))
    a = [loadfile(f)[1] for f in names]
    for r in out:
        p, e, d = (r[x] for x in ["period", "epoch", "width"])
        sign = r["sign"]

        def collect(c):
            q = [measure(v, p, c, d) for v in a]
            z = (
                np.vstack([v for v in q if v.size])
                if any(v.size for v in q)
                else np.empty((0, 5))
            )
            return z

        def score(v):
            if len(v) < 3:
                return 0.0
            return v.mean() * np.sqrt(len(v)) / max(v.std(ddof=1), 1e-6)

        z = collect(e)
        half = collect(e + p / 2)
        if len(z) < 4:
            continue
        n, ap, y, x1, x2 = z.T
        ap *= sign
        y *= sign
        weak = min(score(np.delete(y, j)) for j in range(len(y)))
        odd = n % 2 == 1

        def diff():
            if min(sum(odd), sum(~odd)) < 2:
                return 0.0

            def var(a):
                return a.var(ddof=1) / len(a)

            return (y[odd].mean() - y[~odd].mean()) / np.sqrt(
                var(y[odd]) + var(y[~odd])
            )

        h = sign * score(half[:, 2])
        r.update(
            count=len(z),
            positive=sum(y > 0),
            raw=ap.mean(),
            corrected=y.mean(),
            raw_z=score(ap),
            corrected_z=score(y),
            weak=weak,
            east_z=score(x1),
            north_z=score(x2),
            opposite_z=h,
            parity=diff(),
        )
        r["priority"] = min(
            score(ap) + 1, weak, score(y), r["rank"] + 0.5 * r["held_z"]
        ) - max(
            0,
            abs(h) - 2,
            abs(r["parity"]) - 2,
            abs(r["east_z"]) - 2,
            abs(r["north_z"]) - 2,
        )
    return [r for r in out if "priority" in r]


if __name__ == "__main__":
    lo, hi = map(int, sys.argv[1:3])
    rows = (base / "batch.tsv").read_text().splitlines()[lo:hi]
    records = [r for row in rows for r in check(row)]
    records.sort(key=lambda r: -r["priority"])
    if records:
        write(f"checks{hi}.csv", records)
    for sign in [1, -1]:
        subset = [r for r in records if r["sign"] == sign]
        print(sign, len(subset))
        for r in subset[:5]:
            print(
                r["tic"],
                *[
                    round(r[k], 3)
                    for k in [
                        "period",
                        "priority",
                        "raw_z",
                        "corrected_z",
                        "weak",
                        "held_z",
                        "opposite_z",
                    ]
                ],
            )
