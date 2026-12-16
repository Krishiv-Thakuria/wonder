"""Retain the original scanner and audit which stellar path produces each peak."""

from cmjudge import phase_clean, fetch, np, write, source, pos, ref, pb, pi
from cmscan import binning, fold
import sys


def opposite(a, way, periods):
    # The original scanner adds stellar longitude to time, whereas the epoch
    # of conjunction equals sample time MINUS the sky-position phase offset.
    return fold(a, -way, periods)


def injection():
    import cmorbit

    cmorbit.fold = opposite
    cmorbit.write = lambda path, data: write("forward_" + path, data)
    cmorbit.run(True)


def confirm():
    t, y, w = binning(phase_clean(fetch("search")[0]))
    y = y.astype("f4").astype(float)
    w = w.astype("f4").astype(float)
    rows = []
    for r in source("cmdra_predictions.csv"):
        p, e, d = [float(r[key]) for key in ("p", "e", "d")]
        nb = round(p * 5 / d)
        h = int(round((e - ref) * nb / p)) % nb
        way = int(r["way"])
        co = float(r["z"])
        z = []
        for target in (-way, way):
            # Direct trigonometry instead of the polynomial in the C++ scanner.
            X = pos(t) * target if target else np.zeros((1, len(t)))
            longitude = np.arcsin(X * (pb / p) ** (2 / 3)) / (2 * pi)
            k = np.floor(((t - ref) / p - longitude) * nb + 0.5).astype(int)
            n = ((k - h + 2) % nb < 5).sum(0)
            z.append(int(r["sign"]) * np.dot(y, n) / np.sqrt(np.dot(w, n)))
        rows.append(
            dict(
                way=way,
                coarse_way=-way,
                sign=r["sign"],
                rank=r["rank"],
                p=p,
                published=co,
                mapped=z[0],
                as_labeled=z[1],
                difference=z[0] - co,
            )
        )
    write("cmorientation.csv", rows)
    print(
        "predictions",
        len(rows),
        "max abs difference",
        max(abs(r["difference"]) for r in rows),
    )
    for r in rows:
        if r["rank"] == "1" and r["sign"] == "1":
            print(r)
    from cmverify import test

    test()


if __name__ == "__main__":
    if "--inject" in sys.argv:
        injection()
    else:
        confirm()
