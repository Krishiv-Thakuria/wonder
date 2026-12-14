"""Summarize injection recovery, retaining dimming and brightening maxima for audit."""

import csv, sys
from calibration import Path, base, old, np, write


def report(lo, hi):
    ids = [l.split()[0] for l in (base / "batch.tsv").read_text().splitlines()[lo:hi]]
    available = {int(n.split("-")[2]) for n in old}
    rows = []
    for k in ids:
        if int(k) not in available:
            continue
        path = Path("recovery") / (k + ".csv")
        if path.exists():
            rows.extend(csv.DictReader(path.open()))
        else:
            print("missing", k)
    write(f"recovery{hi}.csv", rows)
    diff = {r["tic"]: 0.0 for r in rows}
    for r in rows:
        if int(r["injected"]) == 0:
            diff[r["tic"]] += int(r["sign"]) * float(r["peak"])
    gap = 13.218643 - 7.312891
    print(
        "largest dim advantage, dim and bright advantages reaching lead gap",
        max(diff.values()),
        sum(v >= gap for v in diff.values()),
        sum(v <= -gap for v in diff.values()),
    )
    for depth, sign in [(0, 1), (0, -1), (100, 1), (266, 1)]:
        group = [
            r for r in rows if int(r["injected"]) == depth and int(r["sign"]) == sign
        ]
        power = np.array([float(r["peak"]) for r in group])
        recovered = np.array([int(r["recovered"]) for r in group])
        print(
            depth,
            sign,
            "searched/recovered/score >=13.218643",
            len(power),
            sum(recovered),
            sum(power >= 13.218643),
            "quartiles",
            np.round(np.percentile(power, [25, 50, 75]), 2),
        )
        if not depth:
            for j in np.argsort(-power)[:5]:
                r = group[j]
                print(
                    r["tic"],
                    round(power[j], 2),
                    round(float(r["period"]), 6),
                    round(float(r["ppm"]), 1),
                )


if __name__ == "__main__":
    report(*map(int, sys.argv[1:3]))
