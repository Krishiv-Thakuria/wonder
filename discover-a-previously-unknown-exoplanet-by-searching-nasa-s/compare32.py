"""Compare dip and brightening scores for the entire long-baseline sample."""

import csv
from pathlib import Path
from measure import write
from broad_hosts import files, stars
from companions import product
import sys


def compare(folder):
    rows = []
    for f in sorted(Path(folder).glob("*.csv")):
        for r in csv.DictReader(f.open()):
            if folder == "ultralong":
                check = min(float(r[k]) for k in ["held_local", "held_scatter"])
                train = float(r["rank"])
            else:
                if int(r["test_n"]) < 3:
                    continue
                check = float(r["test_drop"])
                train = float(r["score"])
            rows.append(dict(**r, check=check, train=train))
    rows.sort(key=lambda r: -r["check"])
    write(folder + "_all.csv", rows)
    for sign in ("1", "-1"):
        a = [r for r in rows if r["sign"] == sign]
        print(
            folder, sign, len(a), [sum(v["check"] >= j for v in a) for j in [2, 2.5, 3]]
        )
        for x in a[:3] + sorted(a, key=lambda x: -x["train"])[:2]:
            print(
                x["tic"],
                round(float(x["period"]), 6),
                round(x["train"], 3),
                round(x["check"], 3),
            )


if __name__ == "__main__":
    if "fetch" in sys.argv:
        for row in stars:
            for f in sum(files(row), []):
                product(f)
    else:
        for folder in sys.argv[1:]:
            compare(folder)
