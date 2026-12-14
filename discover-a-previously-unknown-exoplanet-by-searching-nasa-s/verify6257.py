"""Fast offline remeasurement of both candidate predictions in the other sample.
Requires only the standard library without --create. The cached measurements
are derived data from broad6257.py, not an independent raw extraction.
"""

import csv, gzip, math, sys, io
from collections import defaultdict

cache = "series6257.csv.gz"


def create():
    from broad6257 import fields, clean
    from astropy.io import fits

    with (
        open(cache, "wb") as stream,
        gzip.GzipFile(filename="", mode="wb", fileobj=stream, mtime=0) as gz,
        io.TextIOWrapper(gz, encoding="ascii", newline="") as h,
    ):
        writer = csv.writer(h, lineterminator="\n")
        writer.writerow(["group", "series", "sector", "btjd", "flux_ppm", "scale"])
        for group in ["spoc", "qlp"]:
            for f in fields(group):
                sector = int(fits.getheader(f)["SECTOR"])
                for j, label in enumerate(["corr", "raw"]):
                    for t, y, s in clean(f, group, j):
                        writer.writerow([group, label, sector, t, y, s])


def score(model, data):
    p, e, h = (float(model[key]) for key in ["period", "epoch", "width"])
    sign = int(model["sign"])
    numerator = denominator = 0
    counts = 0
    for sector, points in data.items():
        y = sum(v for _, v, _ in points) / len(points)
        v = [
            y - flux
            for t, flux, s in points
            if abs((t - e + p / 2) % p - p / 2) < h / 2
        ]
        w = 1 / points[0][2] ** 2
        numerator += sign * sum(v) * w
        denominator += len(v) * (1 - len(v) / len(points)) * w
        counts += len(v)
    return numerator / math.sqrt(denominator), counts


def verify():
    all_data = defaultdict(lambda: defaultdict(list))
    with gzip.open(cache, "rt") as f:
        for r in csv.DictReader(f):
            all_data[r["group"], r["series"]][int(r["sector"])].append(
                tuple(float(r[k]) for k in ["btjd", "flux_ppm", "scale"])
            )
    for kind in ["corr", "raw"]:
        results = list(csv.DictReader(open("exchange6257_" + kind + ".csv")))
        a, b = all_data["spoc", kind], all_data["qlp", kind]
        assert set(a).isdisjoint(b) and len(a) == 18 and len(b) == 16
        for source, data in [("spoc", b), ("qlp", a)]:
            models = [r for r in results if r["group"] == source + "_" + kind]
            assert len(models) == 200
            actual = []
            for m in models:
                z, n = score(m, data)
                assert n == int(m["bins"]) and abs(z - float(m["held"])) < 1e-6
                actual.append(z)
            j = actual.index(max(actual))
            best = models[j]
            print(
                source,
                kind,
                "best of 200 in the other sectors",
                best["period"],
                "days, direction",
                best["sign"],
                "original rank",
                best["rank"],
                "held score",
                round(actual[j], 3),
            )
    print("Recomputed 800 exact fixed-timing scores. Sector lists are disjoint.")


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        from fold6257 import fs
        from companions import product

        for f in fs:
            print(product(f), flush=True)
    elif "--create" in sys.argv:
        create()
    else:
        verify()
