"""Local median and clipped trapezoid checks of the most favorable 0.11 d pair."""

from gjlight import phot, np, check
import csv

r = next(csv.DictReader(open("gj_pairs.csv")))
p, e, d = map(float, (r["p"], r["epoch"], r["width"]))
for s, t, y, w in phot():
    c = e + round((t.mean() - e) / p) * p
    x = (t - c) / d
    if min(abs(x)) > 0.5:
        continue
    for name, v in [("corrected", y), ("aperture", w)]:
        m = abs(x) < 0.5
        l = (x < -0.7) & (x > -1.75)
        h = (x > 0.7) & (x < 1.75)
        if not min(sum(m), sum(l), sum(h)):
            continue
        print(
            s, name, "BTJD", round(c, 5), "min, max", np.round([v[m].min(), v[m].max()])
        )
        for f in (np.mean, np.median):
            print(f.__name__, round(0.5 * (f(v[l]) + f(v[h])) - f(v[m])))
        print("clipped", check(t, v, p, e, d).round(1))
