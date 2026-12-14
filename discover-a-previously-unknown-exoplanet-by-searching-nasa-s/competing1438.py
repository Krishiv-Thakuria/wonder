"""Check the highest direct-search aliases and unrelated periods in unbinned flux."""

from transit1438 import data, P, E, np, measure, write
from pathlib import Path
import csv
from motion import fits


def summarize(y):
    if not len(y):
        return [0] * 6
    z = np.array(y)
    b = z[:, 2]
    m = b.mean()
    return (
        len(z),
        sum(b > 0),
        z[:, 1].mean(),
        m,
        b.std(ddof=1) / np.sqrt(len(b)),
        (b.sum() - max(b)) / max(1, len(b) - 1),
    )


def run():
    blocks = list(data())
    table = list(csv.DictReader(open(Path(__file__).with_name("direct1438_all.csv"))))
    out = []
    for sign in ["1", "-1"]:
        for r in [x for x in table if x["sign"] == sign][:5]:
            p, e, d = [float(r[k]) for k in ["period", "epoch", "width"]]
            for method in ["original", "masked"]:
                rows = []
                for sec, a in blocks:
                    t = a[:, 0]
                    if method == "masked":
                        a = a[abs((t - E + P / 2) % P - P / 2) > 0.11]
                    for point in measure(a, p, e, d):
                        rows.append([*point, sec])
                n, pos, raw, avg, err, drop = summarize(rows)
                out.append(
                    dict(
                        period=p,
                        sign=sign,
                        method=method,
                        n=n,
                        pos=pos,
                        raw=raw,
                        depth=avg,
                        error=err,
                        drop=drop,
                    )
                )
                print(
                    round(p, 5),
                    method,
                    *np.round([n, pos, raw, avg, err, drop], 1),
                    flush=True,
                )
    write("competing1438.csv", out)


if __name__ == "__main__":
    run()
