"""Fetch TESS two-minute files for the velocity follow-ups."""

import time
from pathlib import Path

from beatlist import write
from compact109 import cache, collect


def ingest(listing="files156.txt", output="legfiles.csv", count=5):
    cache.mkdir(exist_ok=True)
    names = Path(listing).read_text().splitlines()
    assert len(names) == count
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
    write(output, rows)


if __name__ == "__main__":
    ingest()
