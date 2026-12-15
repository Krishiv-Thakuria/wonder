"""Offline comparison of unrestricted search maxima with the shifted maxima."""

from collections import Counter, defaultdict
from pathlib import Path
import csv, sys


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with open(name, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def above(values, threshold):
    return sum(s >= threshold for s in values)


def analyze(data, partial):
    ref = {}
    for group, name in [("original", "broadgrid.csv"), ("extension", "grid54.csv")]:
        for r in read(Path(__file__).with_name(name)):
            if r["rank"] == "1":
                ref[r["tic"], r["sign"]] = (group, r)
    by_star = defaultdict(dict)
    for row in data:
        k, rep = row["tic"], int(row["rep"])
        assert rep not in by_star[k]
        by_star[k][rep] = (float(row["dip"]), float(row["rise"]))
        if rep == 0:
            for s, label in [("1", "dip"), ("-1", "rise")]:
                r = ref[k, s][1]
                assert abs(float(r["score"]) - float(row[label])) < 2e-6
                for prop in ("period", "epoch"):
                    assert abs(float(r[prop]) - float(row[label + "_" + prop])) < 2e-6
    assert partial or len(by_star) == 84
    n = len(next(iter(by_star.values()))) - 1
    assert n > 0
    for trials in by_star.values():
        assert set(trials) == set(range(n + 1))
    fields = []
    for group in ("original", "extension", "both"):
        ids = sorted(k for k in by_star if group in (ref[k, "1"][0], "both"))
        if not ids:
            continue
        trials = []
        for rep in range(n + 1):
            a = {k: by_star[k][rep] for k in ids}
            diag = dict(group=group, fields=len(ids), rep=rep)
            for s, label in enumerate(["dip", "rise"]):
                best = max(a, key=lambda k: a[k][s])
                diag[label] = a[best][s]
                diag[label + "_tic"] = best
                diag[label + "_wins"] = sum(
                    all(v[s] > b[s] for j, b in by_star[k].items() if rep != j)
                    for k, v in a.items()
                )
                diag[label + "_both_wins"] = sum(
                    all(v[s] > max(b) for j, b in by_star[k].items() if rep != j)
                    and v[s] > v[1 - s]
                    for k, v in a.items()
                )
            trials.append(diag)
        fields.extend(trials)
        print(group, trials[0])
        for label in ["dip", "rise"]:
            print(
                label,
                Counter(d[label + "_tic"] for d in trials[1:]).most_common(4),
                "count at least as many winners",
                above(
                    (d[label + "_wins"] for d in trials[1:]), trials[0][label + "_wins"]
                ),
            )
    save("groups84.csv", fields)
    results = []
    for k, t in by_star.items():
        group, r = ref[k, "1"]
        peak, rise = t[0]
        other = [v for j, v in t.items() if j]
        z = dict(
            tic=k,
            group=group,
            days=r["period"],
            dip=peak,
            rise=rise,
            margin=round(peak - rise, 6),
            shifts=n,
            own_dip=above((x[0] for x in other), peak),
            own_rise=above((x[1] for x in other), peak),
            own_either=above((max(x) for x in other), peak),
        )
        for name, subset in [("group", group), ("all", "both")]:
            sample = [v for v in fields if v["rep"] and v["group"] == subset]
            z[name + "_dip"] = above((v["dip"] for v in sample), peak)
            z[name + "_either"] = above(
                (max(v["dip"], v["rise"]) for v in sample), peak
            )
        results.append(z)
    results.sort(key=lambda r: -r["dip"])
    save("counts84.csv", results)
    for row in results:
        if row["own_either"] == 0 or row["tic"] in (
            "229650439",
            "237204346",
            "317597583",
            "364186197",
        ):
            print(*row.values())


if __name__ == "__main__":
    analyze(read("rotated84.csv"), "--partial" in sys.argv)
