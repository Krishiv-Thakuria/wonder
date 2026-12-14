"""Sensitivity of the omission check to timing refinement within each training fold."""

from omit_sector import load, mask, np, test, write
from follow import chunks, fit
import csv

a = load("146282666")
table = list(csv.DictReader(open("omitted.csv")))
rows = []
for s in sorted(set(a[:, 1])):
    r = next(v for v in table if int(v["sector"]) == s)
    p, e = float(r["period"]), float(r["epoch"])
    train = a[(a[:, 1] != s) & mask(a[:, 0])]
    # First refine around a pivot near the recent epochs to reduce extrapolation error.
    e += p * np.rint((np.median(train[:, 0]) - e) / p)
    for _ in range(2):
        c = chunks(train, p, e, deg=1)
        e, p, d, f, amp = fit(c, p, e)
    events = test(a[a[:, 1] == s], p, e, d)
    print(int(s), np.round(events, 2))
    for mid, y, raw in events:
        rows.append(
            dict(
                sector=int(s),
                period=p,
                epoch=e,
                duration=d,
                train_ppm=amp,
                mid=mid,
                corrected=y,
                raw=raw,
            )
        )
write("refined.csv", rows)
for key in ["corrected", "raw"]:
    q = np.array([r[key] for r in rows])
    print(key, len(q), sum(q > 0), q.mean(), q.std(ddof=1) / np.sqrt(len(q)))
