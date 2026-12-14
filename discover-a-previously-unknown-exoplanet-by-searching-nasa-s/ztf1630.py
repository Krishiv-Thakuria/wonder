"""Retrieve Palomar exposures of TIC 317593874, the faint star southwest of TOI-1630."""

import ztf1438 as z
from ztf1438 import csv, Path, write
import sys

z.period, z.epoch = 4.57378, 1765.48
z.P, z.E = 4.573769339939406, 1957.5759152766443
z.ra, z.dec = 352.01064920749263, 75.55050617146246


def get():
    rows = z.prepare("1630")
    data = list(z.pairs(rows, inner=58, outer=185, both=True))
    if "--snapshot" in sys.argv:
        lookup = {v["filefracday"]: v for v in rows}
        tab = list(csv.DictReader(Path(__file__).with_name("matched1630.csv").open()))
        data = [
            (lookup[x["filefracday"]], lookup[y["filefracday"]])
            for x, y in zip(tab[::2], tab[1::2])
        ]
    out = [
        dict(
            pair=j,
            role=role,
            **{
                k: v[k]
                for k in (
                    "filefracday",
                    "filtercode",
                    "bjd",
                    "dt",
                    "old",
                    "seeing",
                    "airmass",
                    "maglimit",
                )
            },
        )
        for j, pair in enumerate(data)
        for role, v in zip(("test", "control"), pair)
    ]
    print(len(rows), len(data), flush=True)
    write("pairs1630.csv", out)
    if "--fetch" in sys.argv:
        Path("stamps").mkdir(exist_ok=True)
        for j, pair in enumerate(data):
            for v in pair:
                try:
                    print(j, z.fetch(v), flush=True)
                except Exception as error:
                    print("retry", v["filefracday"], str(error)[:120], flush=True)


if __name__ == "__main__":
    get()
