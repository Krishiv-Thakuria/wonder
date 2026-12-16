"""Review the CM Dra single-trajectory fits and check what lies outside the fitted times."""

from cmjoint import np, array, statekeys, source, write, load, ep, pb, e, p, mad, blocks
from cmvalidate import periods, predict, losses
from cmcompare import raw, profile, assess, reference, eclipse
import sys


def first(row):
    t, y, exp, _ = raw(15)
    sep = abs(eclipse(t))
    good = (sep[:-1] > 0.07) & (sep[1:] > 0.07) & (np.diff(t) < 1.05 * exp / 1440)
    noise = mad(np.diff(y, axis=0)[good], axis=0, scale="normal") / np.sqrt(2)
    scale = float(
        next(
            v
            for v in source("cmcompare.csv")
            if v["sector"] == "15" and v["product"] == "raw"
        )["dilution"]
    )
    x = (t - e + 21 * p) * 24
    for l, h in [(-8, -1), (1, 9)]:
        ok = (x >= l) & (x <= h) & (sep > 0.047 + exp / 2880)
        z = y[ok, 0].copy()
        if int(row["ref"]):
            z -= reference(t, y, t[ok], 6)[:, 0]
        m = profile(t[ok], exp, row) * scale
        result, _ = assess(x[ok] - (l + h) * 0.5, z - np.median(z), m, noise[0], 1)
        yield result["gain"]


def outside(row):
    cycles = {int(v["sector"]): int(v["cycle"]) for v in source("cmwindow.csv")}
    cycles[56] = 19
    for f in source("cmdra_files.csv"):
        s = int(f["sector"])
        t, _ = load(f["name"])
        u = t[np.abs(((t - e + p / 2) % p) - p / 2) < 0.68]
        if not len(u):
            continue
        l = losses(u, array(row, statekeys), float(row["earth"])).sum(0)
        sep = abs(eclipse(u))
        valid = sep > 0.047 + 1 / 1440
        hit = l > 100
        used = np.zeros(len(u), bool)
        if s in cycles:
            x = (u - e - cycles[s] * p) * 24
            for lo, hi in blocks(s):
                used |= (x >= lo) & (x <= hi)
        missed = valid & hit & ~used
        yield dict(
            sector=s,
            n=len(u),
            inwindow=sum(used & valid & hit),
            ineclipse=sum(~valid & hit),
            missed=sum(missed),
            peak=l[missed].max(initial=0.0),
        )


def run(make):
    out = []
    ext = []
    forecasts = []
    for key in ["sap", "pdc"]:
        for w in [6, 0]:
            rows = source(f"cmjoint_{key}{w}.csv")
            parts = source(f"cmjointparts_{key}{w}.csv")
            for way in ["1", "-1"]:
                sols = [r for r in rows if r["way"] == way]
                assert len(sols) == 7
                r = max(sols, key=lambda v: float(v["gain"]))
                g = {
                    (int(v["sector"]), int(v["block"])): float(v["gain"])
                    for v in parts
                    if v["way"] == way and r["seed"] == v["seed"]
                }
                assert len(g) == 32 and abs(sum(g.values()) - float(r["gain"])) < 1e-5
                n = sum(x > 0 for x in g.values())
                print(
                    key,
                    w,
                    way,
                    r["seed"],
                    round(float(r["gain"]), 1),
                    round(float(r["earth"]), 3),
                    n,
                    "26",
                    round(g[26, 0], 1),
                    round(g[26, 1], 1),
                    end=" ",
                )
                if make and way == "1":
                    t1, t2 = first(r)
                    extra = list(outside(r))
                    print(
                        "S15",
                        round(t1, 1),
                        round(t2, 1),
                        "miss",
                        sum(v["missed"] for v in extra),
                    )
                    ext.extend(dict(key=key, ref=w, **v) for v in extra)
                    per, lo, hi = periods(array(r, statekeys))
                    for z in [
                        -21,
                        -20,
                        -13,
                        -12,
                        -11,
                        15,
                        19,
                        20,
                        21,
                        22,
                        38,
                        40,
                        41,
                        44,
                        45,
                        46,
                        47,
                        48,
                    ]:
                        forecasts.extend(dict(ref=w, **b) for b in predict(r, z))
                    out.append(
                        dict(
                            **r,
                            period=per,
                            minimum=lo,
                            maximum=hi,
                            positive=n,
                            early=t1,
                            later=t2,
                        )
                    )
                else:
                    print()
    if make:
        write("cmjointbest.csv", out)
        write("cmjointoutside.csv", ext)
        write("cmjointdates.csv", forecasts)
    else:
        for row in source("cmjointbest.csv"):
            print(
                row["key"], row["ref"], row["period"], "S15", row["early"], row["later"]
            )


if __name__ == "__main__":
    run("--measure" in sys.argv)
