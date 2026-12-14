"""Audit matches by TIC and by ephemeris among catalogued transits."""

from rv1438 import np
import csv
from measure import write

period, epoch = 2.46178628859, 2668.78190393
rows = []
for f in ["toi", "ctoi", "ps"]:
    data = list(csv.DictReader(open(f + ".csv")))
    matches = []
    for r in data:
        k = r.get("TIC ID", r.get("tic_id", "")).replace("TIC ", "")
        label = r.get(f.upper(), r.get("pl_name", ""))
        try:
            p = float(r.get("Period (days)", r.get("pl_orbper", "")))
        except (TypeError, ValueError):
            continue
        if p <= 0:
            continue
        same = k == "229650439"
        ref = r.get("Transit Epoch (BJD)", r.get("Epoch (BJD)", ""))
        try:
            e = float(ref) - 2457000
        except (TypeError, ValueError):
            e = np.nan
        ratio = min(
            [1 / 4, 1 / 3, 1 / 2, 2 / 3, 1, 1.5, 2, 3, 4],
            key=lambda q: abs(p / period / q - 1),
        )
        offset = abs(p / period / ratio - 1) * 1900
        if offset > 0.1 and not same:
            continue
        step = period / {0.25: 4, 1 / 3: 3, 0.5: 2, 2 / 3: 3, 1.5: 2}.get(ratio, 1)
        mis = abs((e - epoch + step / 2) % step - step / 2)
        matches.append(
            dict(
                catalog=f,
                tic=k,
                name=label,
                period=p,
                same=same,
                drift_days=offset,
                ratio=ratio,
                epoch_distance_days=mis,
            )
        )
    print(
        f,
        len(data),
        "target",
        [(v["name"], v["period"]) for v in matches if v["same"]],
        "close",
        [(v["name"], v["period"]) for v in matches if not v["same"]],
    )
    rows.extend(matches)
write("notices1438.csv", rows)
