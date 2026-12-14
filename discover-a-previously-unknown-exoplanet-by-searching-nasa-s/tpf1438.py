"""Fetch public TESS target pixels for the independent TOI-1438 aperture check."""

from broad_hosts import files, stars
from companions import product
from pathlib import Path
import sys


def names():
    a, b, c = files(next(row for row in stars if row.startswith("229650439\t")))
    # Interleave seasons for incremental checks
    return [
        f.replace("_lc.fits", "_tp.fits")
        for i in range(max(map(len, [a, b, c])))
        for block in [a, b, c]
        for f in block[i : i + 1]
    ]


if __name__ == "__main__":
    for f in names()[: int(sys.argv[1])]:
        if Path(f).exists():
            continue
        try:
            print(product(f), flush=True)
        except Exception as ex:
            print(f, str(ex)[:100], flush=True)
