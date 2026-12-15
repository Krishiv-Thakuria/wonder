"""Attach TESS file names to independently selected likely white dwarfs."""

import gzip
import sys

import files109
from emberbridge import Path, read, write


def plan(root):
    rows = read("emberstars.csv")
    relevant = {v["tic"] for v in rows}
    mapped = {}
    for s in sorted({int(r[k]) for r in rows for k in ("search", "hold")}):
        with gzip.open(root / f"{s}.txt.gz", "rt") as h:
            for raw in h:
                tic = str(int(raw.split("-")[2]))
                if tic in relevant:
                    mapped[tic, s] = raw.strip().replace(
                        "-s_lc.fits", "-a_fast-lc.fits"
                    )
    table = []
    for r in rows:
        if r["tic"] == "267574918":
            continue
        if float(r["T"]) < 15:
            band = "bright"
        elif float(r["T"]) < 16:
            band = "medium"
        else:
            band = "faint"
        names = {k: mapped[r["tic"], int(r[k])] for k in ["search", "hold"]}
        table.append(dict(tic=r["tic"], band=band, T=r["T"], **names))
    write("emberplan.csv", table)
    print(
        len(table),
        "targets",
        sum(r["band"] == "bright" for r in table),
        "in bright subset",
    )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        files109.root.mkdir(exist_ok=True)
        for s in range(27, 110):
            files109.collect(s)
    plan(
        Path(sys.argv[1])
        if len(sys.argv) > 1 and sys.argv[1] != "--fetch"
        else files109.root
    )
