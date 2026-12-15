"""Do same-season eclipses on two clocks account for a third apparent period?"""

from backward import read, write, np, base, train, cache
from compact109 import collect, load, sector
from scan109 import contrast
from scipy.signal import find_peaks
import sys


def analyze():
    row = next(v for v in read(base / "backhosts.csv") if v["epic"] == "220204960")
    if "--fetch" in sys.argv:
        cache.mkdir(exist_ok=True)
        for f in row["tess"].split():
            collect(f)
    candidates, events = train(row, False)
    hits = [v for v in events if int(v["sign"]) == 1 and int(v["rank"]) == 1]
    deep = []
    for f in row["tess"].split():
        t, y = load(f)
        grid = np.arange(t[0], t[-1], 1 / 480)
        depth, ok = contrast(t, y, grid, 0.092)
        peaks = find_peaks(
            np.where(ok, depth.min(axis=1), 0), distance=135, height=2500
        )[0]
        for i in peaks:
            deep.append(
                dict(sector=sector(f), center=grid[i], pdc=depth[i, 0], sap=depth[i, 1])
            )
    write("quadevents.csv", deep)
    write("quadpred.csv", hits)
    write("quadpeak.csv", candidates[:1])


def identify(deep):
    t = np.array([float(r["center"]) for r in deep])
    for i, v in enumerate(deep):
        pairs = []
        for p in (13.27, 14.42):
            for j in np.flatnonzero(abs(abs(t - t[i]) - p) < 0.12):
                pairs.append((p, t[j], abs(t[j] - t[i])))
        assert len({p[0] for p in pairs}) <= 1, pairs
        v["series"] = pairs[0][0] if pairs else 0
        v["partner"] = pairs[0][1] if pairs else ""
        v["spacing"] = pairs[0][2] if pairs else ""
    return deep


def check():
    hits = read("quadpred.csv")
    c = read("quadpeak.csv")[0]
    deep = identify(read("quadevents.csv"))
    for r in hits:
        t = float(r["center"])
        assert (
            abs(t - (float(c["epoch"]) + float(c["period"]) * int(r["cycle"])))
            < 0.5 / 96 + 1e-6
        )
        x = min(deep, key=lambda v: abs(float(v["center"]) - t))
        dt = float(x["center"]) - t
        r["nearest"] = x["center"]
        r["dt_min"] = 1440 * dt
        r["series"] = (
            x["series"] if abs(dt) <= 0.5 * (0.092 + float(c["width"])) else 0.0
        )
        print(
            r["sector"],
            r["cycle"],
            round(t, 4),
            round(r["dt_min"], 1),
            r["series"],
            round(float(r["combined_z"]), 2),
        )
    write("quadpairs.csv", deep)
    write("quadmatch.csv", hits)
    total = sum(float(v["combined_z"]) for v in hits)
    assert abs(total / np.sqrt(len(hits)) - float(c["score"])) < 1.0e-5
    off = [float(v["combined_z"]) for v in hits if not v["series"]]
    print("events", len(deep), "paired", sum(bool(v["series"]) for v in deep))
    print(
        "off",
        len(off),
        "score",
        sum(off) / np.sqrt(len(off)),
        "fraction aligned",
        1 - sum(off) / total,
    )


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        analyze()
    check()
