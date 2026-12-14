"""Compute pooled comparison and injection counts from committed per-field tables."""

import csv
from pathlib import Path
from collections import defaultdict

root = Path(__file__).parent
fields = defaultdict(dict)
for i in [120, 240, 360, 480]:
    for r in csv.DictReader((root / f"recovery{i}.csv").open()):
        k = (int(r["injected"]), int(r["sign"]))
        assert k not in fields[r["tic"]]
        fields[r["tic"]][k] = r
assert len(fields) == 271 and all(len(q) == 4 for q in fields.values())
print("stars", len(fields))
for sign in [1, -1]:

    def score(a, s):
        return float(a[0, s]["peak"])

    gap = {k: score(a, sign) - score(a, -sign) for k, a in fields.items()}
    print(
        sign,
        "above peak",
        sum(score(a, sign) >= 13.218643 for a in fields.values()),
        "above gap",
        sum(v >= 13.218643 - 7.312891 for v in gap.values()),
        "largest",
        sorted(gap.items(), key=lambda r: -r[1])[:3],
    )
for depth in [100, 266]:
    print(
        depth, "recovered", sum(int(a[depth, 1]["recovered"]) for a in fields.values())
    )
