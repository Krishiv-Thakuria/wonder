"""Measure every interleaved binary orbit of a circular harmonic in training quarters."""

from cbflux import np, profile, prepare, read, fold, dt, start
from cbscan import choose
from beatlist import write
from scipy.optimize import brentq
from pathlib import Path
import sys


def extract(r, v):
    x, b, h, t0, p, d = map(
        float, [r["epoch"], v["p"], r["shift"], v["t0"], r["period"], r["width"]]
    )
    n = round(p / b)
    assert n == 4 and abs(n * b - p) < 1.0e-8
    series = prepare(v, "train")
    frame = profile(series, h, [d])[0]
    z = np.arange(int(np.floor((1600 - x) / b)) + 1)
    centers = x + b * z
    loc = np.floor((centers - start) / dt + 0.5).astype(int)
    out = []
    for cycle, xx, i in zip(z, centers, loc):
        if frame[i, 2] <= 0:
            continue
        t = brentq(
            lambda a, c=xx: a + h * np.sin((a - t0) * 2 * np.pi / b) - c,
            xx - h - 0.01,
            xx + h + 0.01,
        )
        q = int(frame[i, 2]) - 1
        times, sine, y = next(item[1:] for item in series if item[0] == q)
        # Which actual observations survived the mask and contributed to this central bin?
        coord = times + sine * h
        ix = np.floor((coord - start) / dt + 0.5).astype(int)
        inside = abs(ix - i) <= round(0.5 * d / dt)
        off = times[inside] - t
        assert len(off) >= 2
        out.append(
            dict(
                cycle=cycle,
                group=cycle % n,
                q=q,
                mid=t,
                delta_secondary=fold(t, t0 + b * float(v["sep"]), b) * b,
                nbefore=sum(off < 0),
                nafter=sum(off > 0),
                nearest_hours=min(abs(off)) * 24,
                pdc=frame[i, 0],
                sap=frame[i, 1],
            )
        )
    return out


def run():
    k = "4245897"
    v = next(r for r in read("cbstars.csv") if r["kic"] == k)
    path = Path("cbscans") / (k + ".csv")
    rows = read(path if "--measure" in sys.argv else "cb424grid.csv")
    pred = next(r for r in choose(rows) if int(r["sign"]) == 1 and r["rank"] == 1)
    print("selected", pred["period"], pred["epoch"], pred["score"])
    if "--measure" in sys.argv:
        write("cb424grid.csv", rows)
        write("cb424.csv", extract(pred, v))
    a = read("cb424.csv")
    assert len({r["cycle"] for r in a}) == len(a)
    for g in range(4):
        group = [r for r in a if int(r["group"]) == g]
        assert g or len(group) == int(pred["n"])
        for r in group:
            assert int(r["cycle"]) % 4 == g and int(r["q"]) % 3 != 1
        print(
            g,
            len(group),
            sum(min(float(r["pdc"]), float(r["sap"])) > 0 for r in group),
            min(float(r["sap"]) for r in group),
        )
    dt = np.array([float(r["nearest_hours"]) for r in a])
    print(
        "center after secondary [h]",
        24 * float(a[0]["delta_secondary"]),
        "nearest sample [h]",
        dt.min(),
        np.median(dt),
        dt.max(),
    )
    print(
        "half width of mask [h]",
        (0.8 * float(v["swidth"]) * float(v["p"]) + 0.032) * 24,
    )


if __name__ == "__main__":
    run()
