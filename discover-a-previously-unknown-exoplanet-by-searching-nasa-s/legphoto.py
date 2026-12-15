"""Fetch the five TESS short-cadence files in the HD 156668 follow-up."""

import time
from pathlib import Path

from beatlist import write
from compact109 import cache, collect


def ingest():
    cache.mkdir(exist_ok=True)
    names = Path("files156.txt").read_text().splitlines()
    assert len(names) == 5
    rows = []
    for f in names:
        for j in range(3):
            try:
                sha, n = collect(f)
                break
            except Exception:
                if j == 2:
                    raise
                time.sleep(20)
        rows.append(dict(file=f, sha=sha, n=n))
        print(f, n, flush=True)
    write("legfiles.csv", rows)


if __name__ == "__main__":
    ingest()
