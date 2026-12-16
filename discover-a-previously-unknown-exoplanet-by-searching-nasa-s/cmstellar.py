"""Estimate CM Dra binary timing errors by reflecting the primary and secondary eclipses."""

from compact109 import cache, collect, load, read, write, base, np
from cmgeometry import ep, pb, pair
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, least_squares
from scipy.stats import median_abs_deviation as mad

secondary = brentq(lambda x: pair(ep + x)[0], pb * 0.42, pb * 0.58)


def fit(x, y, wing=0):
    # Fit a line to the combined light outside eclipse then reflect the wings.
    side = abs(x) > 47
    X = np.column_stack([x / 80, np.ones(len(x))])
    w = side.astype(float)
    for it in range(4):
        z = y - X @ np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
        s = max(150, mad(z[side], scale="normal"))
        w = side * np.minimum(1.0, 3 * s / np.maximum(abs(z), 1))
    if -min(z) < 3.0e5:
        return
    f = CubicSpline(x, z)
    u = np.arange(4.0, 37.0, 2.0) if not wing else np.arange(12.0, 35.0, 2.0)

    def score(sec):
        a = sec[0] / 60.0
        return (f(a - u) - f(a + u)) / 1500

    best = least_squares(score, [0.0], loss="soft_l1", bounds=(-75.0, 75.0))
    return best.x[0], np.median(abs(score(best.x))) * 1500, -min(z)


def run():
    cache.mkdir(exist_ok=True)
    out = []
    print("Secondary offset from half a cycle, seconds", (secondary - pb / 2) * 86400)
    for v in read(base / "cmdra_files.csv"):
        s = int(v["sector"])
        sha, n = collect(v["name"])
        t, y = load(v["name"])
        if not n:
            continue
        for kind, off in enumerate((0, secondary)):
            k = np.rint((t - ep - off) / pb).astype(int)
            dx = (t - ep - off - k * pb) * 1440
            for j in np.unique(k):
                q = (k == j) & (abs(dx) < 80)
                u = dx[q]
                if (
                    len(u) < 68
                    or min(u) > -65
                    or max(u) < 65
                    or max(np.diff(u[abs(u) < 45]), default=20) > 2.1
                ):
                    continue
                vals = [fit(u, y[q, h], mode) for h, mode in [(1, 0), (0, 0), (1, 1)]]
                if any(a is None for a in vals):
                    continue
                out.append(
                    dict(
                        sector=s,
                        kind=kind,
                        cycle=j,
                        expected=ep + j * pb + off,
                        n=q.sum(),
                        sap=vals[0][0],
                        pdc=vals[1][0],
                        outer=vals[2][0],
                        asymmetry=vals[0][1],
                        depth=vals[0][2],
                    )
                )
    write("cmstellar.csv", out)
    stats = []
    for s in sorted({a["sector"] for a in out}):
        r = dict(sector=s)
        for kind in (0, 1):
            d = [a for a in out if a["sector"] == s and a["kind"] == kind]
            key = ["prim", "sec"][kind]
            r[key + "_n"] = len(d)
            for item in ("expected", "sap", "pdc", "outer", "asymmetry", "depth"):
                r[key + "_" + item] = np.median([a[item] for a in d])
            r[key + "_scatter"] = mad([a["sap"] for a in d], scale="normal")
        r["lag"] = r["sec_sap"] - r["prim_sap"]
        stats.append(r)
        print(
            s,
            r["prim_n"],
            r["sec_n"],
            *[
                round(r[k], 2)
                for k in ("prim_sap", "prim_scatter", "sec_sap", "sec_scatter", "lag")
            ],
        )
    write("cmstellarsectors.csv", stats)
    print(len(out), len(stats))


if __name__ == "__main__":
    run()
