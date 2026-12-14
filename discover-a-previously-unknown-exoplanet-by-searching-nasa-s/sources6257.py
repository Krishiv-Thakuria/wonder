"""TESS contamination budget, known eclipsing sources and CHEOPS coverage of TIC 237204346."""

from neighbors1438 import cheops, tic
from gaia_eb import region


def gaia(target):
    for label, x, y in [("control", 207.453977, -63.504977), target]:
        print("Gaia DR3 EB", label, [r["Source"] for r in region(x, y)])


target = ("TOI6257", 293.32347912056576, 76.92169774116981)
if __name__ == "__main__":
    tic(237204346, *target[1:], 210e-6, "6257")
    for f in [gaia, cheops]:
        try:
            f(target)
        except Exception as ex:
            print(f.__name__, str(ex)[:100], flush=True)
