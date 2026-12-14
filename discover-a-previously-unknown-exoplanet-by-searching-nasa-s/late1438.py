"""Raw versus pipeline comparison at the two long TCE sequences."""

from transit1438 import data, np, P, E, write
from motion import measure
from pathlib import Path
import csv


def test():
    rows = []
    for s, a in data():
        t = a[:, 0]
        a = a[abs((t - E + P / 2) % P - P / 2) > 0.10]
        for p, e, d in [
            (1543.38, 1799.46, 14.4809 / 24),
            (137.865, 1794.5, 5.05947 / 24),
        ]:
            y = measure(a, p, e, d, 1)
            z = measure(a, p, e, d, 0)
            for r, v in zip(y, z):
                n, ap, cor, x, w = r
                rows.append(
                    dict(
                        period=p,
                        epoch=e + n * p,
                        sector=s,
                        raw=ap,
                        corrected=cor,
                        east=x,
                        north=w,
                        raw_simple=v[1],
                        corrected_simple=v[2],
                    )
                )
                print(
                    s,
                    p,
                    round(e + n * p, 3),
                    np.round([ap, cor, v[1], v[2]], 1),
                    flush=True,
                )
    write("late1438.csv", rows)


if __name__ == "__main__":
    test()
