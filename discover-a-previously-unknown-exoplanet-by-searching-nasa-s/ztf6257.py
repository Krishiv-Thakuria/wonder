"""Use actual ZTF exposures near the 5.77-arcsec Gaia companion to TOI-6257."""

import ztf1438 as z
from ztf1438 import np, csv, Path, write, sys


def setup():
    z.ra, z.dec = 293.3250381156502, 76.92013397730956
    tab = list(csv.DictReader(Path(__file__).with_name("fits6257.csv").open()))
    for model in ["pooled", "spoc"]:
        r = next(
            r for r in tab if r["col"] == "0" and r["group"] == r["model"] == model
        )
        if model == "pooled":
            z.period, z.epoch = map(float, [r["period"], r["epoch"]])
        else:
            z.P, z.E = map(float, [r["period"], r["epoch"]])


def matched():
    setup()
    a = z.prepare("6257")
    print("footprints", len(a), flush=True)
    choices = list(z.pairs(a, inner=100, outer=300, both=True))
    if "--snapshot" in sys.argv:
        lookup = {v["filefracday"]: v for v in a}
        tab = list(csv.DictReader(Path(__file__).with_name("matched6257.csv").open()))
        choices = [
            (lookup[x["filefracday"]], lookup[y["filefracday"]])
            for x, y in zip(tab[::2], tab[1::2])
        ]
    print("pairs", len(choices), flush=True)
    out = [
        dict(
            pair=i,
            role=role,
            **{
                k: r[k]
                for k in [
                    "filefracday",
                    "filtercode",
                    "bjd",
                    "dt",
                    "old",
                    "maglimit",
                    "seeing",
                    "airmass",
                ]
            },
        )
        for i, pair in enumerate(choices)
        for role, r in zip(["test", "control"], pair)
    ]
    write("pairs6257.csv", out)
    if "--fetch" in sys.argv:
        Path("stamps").mkdir(exist_ok=True)
        for i, pair in enumerate(choices):
            for r in pair:
                try:
                    print(i, z.fetch(r), flush=True)
                except Exception as e:
                    print(str(e)[:100], flush=True)


if __name__ == "__main__":
    matched()
