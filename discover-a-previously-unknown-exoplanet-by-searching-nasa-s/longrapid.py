"""Repeat the short-period scan across widely separated seasons, keeping the middle years out."""

from rapidhost import Path, inputs, run
from broad_hosts import files, stars
from concurrent.futures import ProcessPoolExecutor
import sys


def one(row):
    a, b, c = files(row)
    if min(len(a), len(c)) < 2 or not all(Path(f).exists() for f in a + b + c):
        return
    run(row, (a + b, c))


if __name__ == "__main__":
    Path("ultralong").mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(one, stars))
    if "--partial" not in sys.argv:
        for row in stars:
            a, b, c = files(row)
            if min(len(a), len(c)) >= 2:
                assert Path("ultralong", row.split()[0] + ".csv").exists()
