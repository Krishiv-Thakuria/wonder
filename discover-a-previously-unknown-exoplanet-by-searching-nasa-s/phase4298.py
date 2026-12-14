"""Forecast the circular radial velocity bases using public exposure times only."""

from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.utils import iers
import astropy.units as u
import csv, numpy as np
from measure import write

iers.conf.auto_download = False
site = EarthLocation.from_geodetic(-70.7346 * u.deg, -29.2584 * u.deg, 2400 * u.m)
star = SkyCoord(35.988214 * u.deg, -34.109436 * u.deg)
rows = []
for r in csv.DictReader(open("eso146282666.csv")):
    if (
        r["instrument"] not in ["HARPS", "NIRPS"]
        or r["target"].replace(" ", "") != "HD14989"
    ):
        continue
    t = Time(
        float(r["mjd_obs"]) + float(r["exposure"]) / 172800,
        format="mjd",
        scale="utc",
        location=site,
    )
    b = (t.tdb + t.light_travel_time(star)).jd - 2457000
    row = dict(
        id=r["dp_id"], instrument=r["instrument"], release=r["release_date"], btjd=b
    )
    for key, period, epoch in [
        ("short", 9.99498949, 4187.93096),
        ("long", 28.896302, 1398.33255),
    ]:
        ph = ((b - epoch) / period) % 1
        row[key + "_phase"] = ph
        row[key + "_velocity"] = -np.sin(2 * np.pi * ph)
    rows.append(row)
write("rv_phase.csv", rows)
for inst in ["HARPS", "NIRPS"]:
    q = [r for r in rows if r["instrument"] == inst]
    X = np.array([[1, r["short_velocity"], r["long_velocity"]] for r in q])
    print(inst, np.round(X, 3))
    print(
        "correlation",
        np.corrcoef(X[:, 1:].T)[0, 1].round(3),
        "errors at unit single-exposure noise",
        np.sqrt(np.linalg.inv(X.T @ X).diagonal()).round(2),
    )
