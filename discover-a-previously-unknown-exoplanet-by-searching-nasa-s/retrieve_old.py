"""Download a fixed subset of the historical product list, resuming by filename."""

from pathlib import Path
import time, sys
from fetch import fetch

base = Path(__file__).parent


def get(lo, hi):
    keys = {r.split()[0] for r in (base / "batch.tsv").read_text().splitlines()[lo:hi]}
    names = [
        n
        for n in (base / "oldfiles.txt").read_text().splitlines()
        if str(int(n.split("-")[2])) in keys
    ]
    for n in names:
        if not Path(n).exists():
            time.sleep(1.5)
            print(n, flush=True)
            fetch(
                "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                + n
            )
    missing = [n for n in names if not Path(n).exists()]
    print(len(names), len(missing))
    if missing:
        raise ValueError(missing)


if __name__ == "__main__":
    get(int(sys.argv[1]), int(sys.argv[2]))
