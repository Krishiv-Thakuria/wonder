"""Compare the proposed dip to alternating events and half orbits. Use binned residuals."""

import csv, gzip, numpy as np
from measure import write
from collections import defaultdict
from math import sqrt


def read():
    data = defaultdict(list)
    for r in csv.DictReader(gzip.open("series6257.csv.gz", "rt")):
        data[r["series"], r["group"], r["sector"]].append(
            [float(r[k]) for k in ["btjd", "flux_ppm", "scale"]]
        )
    return data


def events(data):
    clock = next(csv.DictReader(open("model6257.csv")))
    P, E = float(clock["period"]), float(clock["btjd80"])
    assert (
        clock["group"] == "combined"
        and clock["mode"] == "target"
        and clock["col"] == "0"
    )
    rows = []
    for (series, group, s), a in data.items():
        t, y, sigma = np.array(a).T
        for phase in [0, 0.5]:
            n = np.rint((t - E) / P - phase).astype(int)
            x = (t - E - (n + phase) * P) * 24
            for i in np.unique(n[abs(x) < 2]):
                mid = (n == i) & (abs(x) < 2)
                left = (n == i) & (x < -3) & (x > -9)
                right = (n == i) & (x > 3) & (x < 9)
                if min(mid.sum(), left.sum(), right.sum()) < 4:
                    continue
                depth = 0.5 * (y[left].mean() + y[right].mean()) - y[mid].mean()
                var = sigma[0] ** 2 * (
                    1 / mid.sum() + 0.25 / left.sum() + 0.25 / right.sum()
                )
                rows.append(
                    dict(
                        series=series,
                        group=group,
                        sector=int(s),
                        cycle=i + 80,
                        phase=phase,
                        center_n=mid.sum(),
                        left_n=left.sum(),
                        right_n=right.sum(),
                        depth=depth,
                        sigma=sqrt(var),
                    )
                )
    return rows


def stats(a):
    w = np.array([1 / r["sigma"] ** 2 for r in a])
    w /= w.sum()
    y = np.array([r["depth"] for r in a])
    mu = w @ y
    sd = sqrt(sum((w * (y - mu)) ** 2) * len(y) / (len(y) - 1))
    leave = [(mu - w[i] * x) / (1 - w[i]) for i, x in enumerate(y)]
    return [
        len(a),
        sum(y > 0),
        round(mu, 2),
        round(sd, 2),
        round(y.mean(), 2),
        round(min(leave), 2),
        round(max(leave), 2),
    ]


if __name__ == "__main__":
    rows = events(read())
    write("guard6257.csv", rows)
    for s in ["corr", "raw"]:
        a = [r for r in rows if r["series"] == s and r["phase"] == 0]
        print(s, "all", stats(a))
        for flag in [0, 1]:
            print(s, flag, stats([r for r in a if r["cycle"] % 2 == flag]))
        for g in ["spoc", "qlp"]:
            print(s, g, stats([r for r in a if r["group"] == g]))
        print(
            s,
            "opposite",
            stats([r for r in rows if r["series"] == s and r["phase"] == 0.5]),
        )
