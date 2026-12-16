"""Estimate luminosity fractions and linear limb profiles from mutual eclipses."""

from cmstellar import (
    np,
    read,
    base,
    load,
    mad,
    least_squares,
    ep,
    write,
)
from cmshape import occult, source
from cmrotate import dates
from cmstars import stars


def profiles(k, star):
    ab, inc, rad = star.ab, star.inc, star.rad
    # Integrate one standard exposure around each offset from conjunction.
    x = np.arange(-1680, 1681) / 40
    t = ep + k * star.secondary + (x[:, None] + np.arange(-8, 9) * 2 / 17) / 1440
    X, Z = star.pair(t.ravel())
    d = ab * np.hypot(X, Z * np.cos(inc)) / rad[k]
    a = np.array(
        [
            occult(d, rad[1 - k] / rad[k], u, 0.0).reshape(t.shape).mean(1)
            for u in [0.0, 1.0]
        ]
    )
    return x, a[0], a[1]


def event(t, y, rec):
    center = float(rec["expected"]) + float(rec["sap"]) / 86400
    x = (t - center) * 1440
    use = abs(x) < 80
    x = x[use]
    y = y[use]
    flank = abs(x) > 47
    A = np.column_stack([np.ones(len(x)), x / 80.0])
    w = flank.astype(float)
    for _ in range(4):
        r = A @ np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0] - y
        sd = max(200, mad(r[flank], scale="normal"))
        w = flank * np.minimum(1.0, 3 * sd / np.maximum(abs(r), 1))
    take = abs(x) < 42
    return x[take], r[take]


def fit(s, k, pieces, grid, star):
    rad = star.rad
    x, f = np.hstack(pieces)
    u, a, b = grid
    m = np.vstack([np.interp(x, u, h) for h in (a, b)])

    def model(v):
        L, h = v
        return 1.0e6 * L * ((1 - h) * m[0] + h * m[1] * 2 / 3) / (1 - h / 3)

    def residual(v):
        return (f - model(v)) / 1400

    opt = least_squares(
        residual, [0.5, 0.45], loss="soft_l1", bounds=([0.2, 0], [0.7, 1])
    )
    L, h = opt.x
    r = f - model(opt.x)
    central = L / rad[k] ** 2 / (1 - h / 3)
    return dict(
        geometry=star.name,
        sector=s,
        star=k + 1,
        events=len(pieces),
        n=len(x),
        light=L,
        u=h,
        central=central,
        med_abs_ppm=np.median(abs(r)),
        med_edge_ppm=np.median(r[abs(x) > 26]),
        med_middle_ppm=np.median(r[abs(x) < 12]),
    )


def main():
    files = {int(r["sector"]): r["name"] for r in read(base / "cmdra_files.csv")}
    eclipses = source("cmstellar.csv")
    out = []
    for star in stars:
        tables = [profiles(k, star) for k in (0, 1)]
        for s in dates:
            t, y = load(files[s])
            for k in (0, 1):
                v = [
                    event(t, y[:, 1], r)
                    for r in eclipses
                    if int(r["sector"]) == s and int(r["kind"]) == k
                ]
                out.append(fit(s, k, v, tables[k], star))
        for k in (0, 1):
            rows = [r for r in out if r["geometry"] == star.name and r["star"] == k + 1]
            print(
                star.name,
                k + 1,
                sum(r["events"] for r in rows),
                *[
                    round(np.median([r[f] for r in rows]), 5)
                    for f in [
                        "light",
                        "u",
                        "central",
                        "med_abs_ppm",
                        "med_middle_ppm",
                        "med_edge_ppm",
                    ]
                ],
            )
    write("cmdisks.csv", out)


if __name__ == "__main__":
    main()
