"""Count signed out-of-sample events without treating multiple peaks as new stars."""

from pathlib import Path
import csv, sys, numpy as np
from measure import write

base = Path(__file__).parent


def report(lo, hi):
    records = []
    fields = 0
    early = {
        int(n.split("-")[2]) for n in (base / "oldfiles.txt").read_text().splitlines()
    }
    for line in (base / "batch.tsv").read_text().splitlines()[lo:hi]:
        k = line.split()[0]
        if int(k) not in early:
            continue
        f = Path("joint") / (k + ".csv")
        if not f.exists():
            print("missing", k)
            continue
        fields += 1
        records.extend(csv.DictReader(f.open()))
    print(fields, "fields with archive")
    write(f"joint{hi}.csv", records)
    for sign in [1, -1]:
        subset = [
            r for r in records if float(r["sign"]) == sign and float(r["held_n"]) >= 2
        ]
        scores = np.array([float(r["held_z"]) for r in subset])
        strongest = {}
        for r in subset:
            if r["tic"] not in strongest:
                strongest[r["tic"]] = float(r["held_z"])
        for label, a in [("all", scores), ("top", np.array(list(strongest.values())))]:
            print(
                sign,
                label,
                len(a),
                round(a.mean(), 3),
                sum(a >= 2),
                sum(a <= -2),
                sum(a >= 3),
                sum(a <= -3),
            )


if __name__ == "__main__":
    report(*map(int, sys.argv[1:3]))
