"""Summarize all eligible season-split searches and robustness to one unusual event."""

from broad_hosts import stars, files, Path, np, write
from earlier_test import inputs, measure, csv
import sys


def collect(full=True):
    a = []
    for line in stars:
        k = line.split()[0]
        first, last, middle = files(line)
        if min(len(first), len(middle)) < 2:
            continue
        f = Path("multihost", k + ".csv")
        if not full and not f.exists():
            continue
        a.extend(csv.DictReader(f.open()))
    a.sort(key=lambda r: -float(r["held_z"]))
    print("fields, total", len(set(r["tic"] for r in a)), len(a))
    write("multi.csv", a)
    for sign in ["1", "-1"]:
        q = [r for r in a if r["sign"] == sign and float(r["held_n"]) >= 3]
        print(
            sign,
            len(q),
            *[sum(float(r["held_z"]) >= v for r in q) for v in [2, 3, 4]],
            sum(float(r["held_z"]) <= -3 for r in q),
        )
        for r in q[:4]:
            print(
                r["tic"],
                *[
                    round(float(r[v]), 3)
                    for v in ("period", "ppm", "held_ppm", "held_z")
                ],
            )
    return a


def robust(a):
    out = []
    for r in a:
        if float(r["held_n"]) < 3 or float(r["held_z"]) < 2.5:
            continue
        k = r["tic"]
        p, e, d, s = [float(r[v]) for v in ["period", "epoch", "width", "sign"]]
        first, last, middle = files(next(row for row in stars if row.split()[0] == k))
        for subset, names in [("train", first + last), ("check", middle)]:
            _, b = inputs(k, names)
            q = [measure(x, p, e, d) for x in b]
            z = np.vstack([u for u in q if u.size])
            v = z[:, 2] * s
            w = z[:, 1] * s
            vals = [
                v.mean(),
                np.median(v),
                np.sort(v)[:-1].mean(),
                w.mean(),
                np.sort(w)[:-1].mean(),
            ]
            out.append(
                dict(
                    tic=k,
                    sign=s,
                    period=p,
                    subset=subset,
                    n=len(v),
                    pos=sum(v > 0),
                    mean=vals[0],
                    median=vals[1],
                    omit=vals[2],
                    raw=vals[3],
                    omit_raw=vals[4],
                    strongest_cycle=z[v.argmax(), 0],
                    maximum=v.max(),
                )
            )
            print(k, s, subset, len(v), sum(v > 0), np.round(vals, 1), flush=True)
    write("multi_checks.csv", out)


if __name__ == "__main__":
    robust(collect("--partial" not in sys.argv))
