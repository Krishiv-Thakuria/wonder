"""Summarize a fixed prefix of the masked companion sample; preserve both signs."""

import csv, sys
from pathlib import Path

base = Path(__file__).parent


def collect(n):
    rows = []
    for line in (base / "additional.tsv").read_text().splitlines()[:n]:
        k = line.split()[0]
        for r in csv.DictReader(open("peaks" + k + ".csv")):
            r["combined"] = float(r["rank"]) + float(r["held_score"])
            rows.append(r)
    rows.sort(key=lambda r: -r["combined"])
    with open("companions_out.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for sign in ("1", "-1"):
        subset = [r for r in rows if r["sign"] == sign]
        print(
            sign,
            len(subset),
            sum(float(r["held_n"]) > 0 for r in subset),
            sum(float(r["held_score"]) >= 2 for r in subset),
        )
        for r in subset[:4]:
            print(
                r["tic"],
                *[
                    round(float(r[x]), 3)
                    for x in [
                        "period",
                        "rank",
                        "n",
                        "pos",
                        "held_n",
                        "held_pos",
                        "held_score",
                    ]
                ],
            )


if __name__ == "__main__":
    collect(int(sys.argv[1]))
