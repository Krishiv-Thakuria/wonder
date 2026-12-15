"""Examine both control peaks on Kepler-38, including the reference windows."""

from cbflux import prepare, read, np, fold
from beatlist import write
from scipy.optimize import brentq
import sys

# Six unblended measured times and widths from Orosz et al. (2012)
# https://arxiv.org/pdf/1208.3712 Table 1. Times in BJD - 2455000.
measurements = [
    (1, 36.10896, 0.825),
    (3, 244.00847, 0.8),
    (5, 451.93756, 0.884),
    (7, 659.71862, 0.701),
    (8, 762.33371, 0.348),
    (9, 867.38194, 0.60),
]


def run():
    rows = [
        r
        for r in read("cbcontroltest.csv")
        if r["kic"] == "6762829" and r["rank"] == "1"
    ]
    dip = next(r for r in rows if int(r["sign"]) == 1)
    rise = next(r for r in rows if int(r["sign"]) == -1)
    v = next(r for r in read("cbcontrols.csv") if r["kic"] == dip["kic"])
    h = float(dip["shift"])
    assert abs(h - float(rise["shift"])) < 1.0e-8
    e, p, b, t0 = map(float, (dip["epoch"], dip["period"], v["p"], v["t0"]))
    diff = []
    for j, time, dur in measurements:
        x = e + p * (j - 1)
        t = brentq(
            lambda a: a + h * np.sin((a - t0) * 2 * np.pi / b) - x,
            x - h - 0.01,
            x + h + 0.01,
        )
        diff.append((t - time - 167) * 24)
        assert abs(diff[-1]) < dur * 12
    print("six Kepler-38 residuals [hours]", np.round(diff, 3))
    if "--measure" in sys.argv:
        series = {q: (t + h * s, y) for q, t, s, y in prepare(v, "all")}
        out = []
        for part in ("train", "test"):
            for r in read("cbcontrol" + part + "events.csv"):
                if r["kic"] != rise["kic"] or r["rank"] != "1" or r["sign"] != "-1":
                    continue
                x, z = series[int(r["q"])]
                mid = float(r["projected"])
                a = x - mid
                z = z.mean(1)
                d = float(rise["width"])
                left = (a >= -1.7 * d) & (a <= -0.7 * d)
                right = (a >= 0.7 * d) & (a <= 1.7 * d)
                center = abs(a) <= d / 2
                baseline = (abs(a) > 1.8 * d) & (abs(a) < 3 * d)
                row = dict(
                    part=part, q=r["q"], cycle=r["cycle"], gap=fold(mid, e, p) * p
                )
                for label, mask in [
                    ("left", left),
                    ("center", center),
                    ("right", right),
                    ("far", baseline),
                ]:
                    row[label] = np.mean(z[mask]) if mask.any() else ""
                    row["n_" + label] = int(mask.sum())
                out.append(row)
        write("cb38.csv", out)
    data = read("cb38.csv")
    for part in ("train", "test"):
        sample = [r for r in data if r["part"] == part]
        offsets = [float(r["gap"]) for r in sample]
        med = [
            round(np.median([float(r[k]) for r in sample if r[k]]))
            for k in ["left", "center", "right", "far"]
        ]
        print(part, len(sample), round(min(offsets), 3), round(max(offsets), 3), med)
        assert all(
            0.70 * float(rise["width"]) <= a <= 1.70 * float(rise["width"])
            for a in offsets
        )


if __name__ == "__main__":
    run()
