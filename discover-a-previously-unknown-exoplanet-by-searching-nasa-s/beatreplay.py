"""Diagnostic using already searched training observations only."""

from beathold import read, one, np
from beatsweep import scan_one
from pathlib import Path
import sys
from beatfetch import run


def replay(k):
    f = Path("beatpool") / f"{k}.csv"
    rows = read(f) if f.exists() else scan_one(k)
    a, ev, s = one(k, [r for r in rows if int(r["rank"]) <= 3], "train")
    maxima = np.max(s, axis=0)
    print(k, len(ev), a[0]["weak"], np.quantile(maxima, [0.95, 0.999]))


if __name__ == "__main__":
    for k in ("5475431", "4242147"):
        if "--fetch" in sys.argv:
            run("train", only=k)
        replay(k)
