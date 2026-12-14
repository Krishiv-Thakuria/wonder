"""Check refitted window depths, Palomar phases and possible future times from the physical fit."""

from shape1630 import model, windows, np, origin, write, R_earth, R_sun
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, SkyCoord
import astropy.units as u
from pathlib import Path
import csv, sys

base = Path(__file__).parent


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def table():
    data = [r for r in read("shape1630.csv") if r["product"] == "corrected"]
    assert all(int(r["success"]) for r in data)
    assert len(data) == 401
    return np.array(
        [
            [float(r[k]) for k in ("period", "btjd", "impact", "radius_earth", "hours")]
            for r in data
        ]
    )


def geo(t):
    direction = SkyCoord(352.016673, 75.552602, unit="deg").cartesian.xyz.value
    q = Time(2457000 + t, format="jd", scale="tdb")
    for _ in range(3):
        lag = (
            direction
            @ get_body_barycentric("earth", q).xyz.to_value(u.au)
            * 499.004784
            / 86400
        )
        q = Time(2457000 + t - lag, format="jd", scale="tdb")
    return q.utc.isot


def dates(a):
    samples = [r for r in read(base / "matched1630.csv") if r["role"] == "test"]
    observed = np.array([float(r["bjd"]) for r in samples])
    p, e, b, r, h = [v[:, None] for v in a.T]
    offsets = ((observed - e + p / 2) % p - p / 2) * 1440
    out = []
    for row, q in zip(samples, offsets.T):
        out.append(
            dict(
                file=row["filefracday"],
                band=row["filtercode"],
                minutes=q[0],
                within=sum(abs(q[1:]) < h[1:, 0] * 30),
            )
        )
    write("palomar_phase1630.csv", out)
    print(
        "red offsets",
        [(round(v["minutes"]), v["within"]) for v in out if v["band"] != "zg"],
    )
    cycles = np.arange(360, 460)
    tt = e + p * cycles
    lo = np.percentile((tt - h / 48)[1:], 2.5, axis=0)
    hi = np.percentile((tt + h / 48)[1:], 97.5, axis=0)
    dl, du = np.percentile(1440 * (tt[1:] - tt[0]), [2.5, 97.5], axis=0)
    out = []
    for j, (first, mid, last) in enumerate(zip(geo(lo), geo(tt[0]), geo(hi))):
        if mid[:10] < "2026-12-15":
            continue
        dt = (
            abs((tt[0, j] - 3654.567185 + 12.0557353 / 2) % 12.0557353 - 12.0557353 / 2)
            * 24
        )
        out.append(
            dict(
                cycle=cycles[j],
                bjd_tdb=tt[0, j] + 2457000,
                mid_utc=mid[:16],
                early_utc=first[:16],
                late_utc=last[:16],
                lo_minutes=dl[j],
                hi_minutes=du[j],
                known_hours=dt,
            )
        )
    write("times1630.csv", out)
    print("first forecast", out[0])


def moments(a):
    P, E, b, r, h = a[0]
    k = r * R_earth.value / R_sun.value / 0.83
    dt, loss, *_ = model.profile(0.95, 0.83, 0.40, 0.20, b * b, k)
    out = []
    for s, n, x, y, B, sigma in windows():
        # The local reference on each side of the epoch comes from the initial period scan.
        from shape1630 import p, e

        u = x - (E + (n - origin) * P - e - n * p) * 1440
        z = -np.interp(abs(u), dt, loss, right=0.0) / loss[0]
        z -= B @ (B.T @ z)
        depth = (z @ y) / (z @ z)
        out.append(dict(sector=s, cycle=n - origin, raw=depth[0], corrected=depth[1]))
    write("depth1630.csv", out)
    for name, group in [
        ("all", out),
        ("even", [v for v in out if v["cycle"] % 2 == 0]),
        ("odd", [v for v in out if v["cycle"] % 2]),
    ]:
        for q in ["raw", "corrected"]:
            v = np.array([r[q] for r in group])
            print(
                name,
                q,
                len(v),
                sum(v > 0),
                np.mean(v),
                np.std(v, ddof=1) / np.sqrt(len(v)),
            )
    y = np.array([v["corrected"] for v in out])
    s = np.array([v["sector"] for v in out])
    d = [y[s != k].mean() for k in np.unique(s)]
    print("omitting each sector", min(d), max(d))


if __name__ == "__main__":
    a = table()
    dates(a)
    if "--offline" not in sys.argv:
        moments(a)
