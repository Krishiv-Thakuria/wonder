"""Forecast transits conditional on a linear ephemeris. Convert from BJD to UTC."""

from astropy.coordinates import SkyCoord, get_body_barycentric, get_sun
from astropy.time import Time
import astropy.units as u
from measure import write
import numpy as np
from pathlib import Path
import csv


def utc(bt):
    # Geocentric conversion. A terrestrial site's additional correction is < 22 ms.
    pos = SkyCoord(280.923772, 74.93784, unit="deg").cartesian.xyz.value
    t = Time(bt + 2457000, format="jd", scale="tdb")
    for _ in range(3):
        correction = (
            pos
            @ get_body_barycentric("earth", t).xyz.to_value(u.au)
            * 499.004784
            / 86400
        )
        t = Time(bt + 2457000 - correction, format="jd", scale="tdb")
    return t.utc


def main():
    records = list(csv.DictReader(open(Path(__file__).with_name("physical1438.csv"))))

    def col(k):
        return np.array([float(r[k]) for r in records])

    cycles = np.arange(1097, 1256)
    mid = col("btjd400")[:, None] + col("period")[:, None] * (cycles[None, :] - 400)
    d = col("hours")[:, None] / 48
    center = mid[0]
    lo, hi = np.percentile(mid[1:], [2.5, 97.5], axis=0)
    ing = np.percentile((mid - d)[1:], 2.5, axis=0)
    egr = np.percentile((mid + d)[1:], 97.5, axis=0)

    def gap(p, e):
        return 24 * abs((center - e + p / 2) % p - p / 2)

    bg = gap(5.13967, 1683.6256)
    cg = gap(9.428089, 1689.9136)
    table = []
    for i, (cy, early, t, late) in enumerate(
        zip(cycles, utc(ing).isot, utc(center).isot, utc(egr).isot)
    ):
        if not "2026-12-15" <= t < "2028-01-01":
            continue
        table.append(
            dict(
                cycle=int(cy),
                mid_bjd_tdb=round(2457000 + center[i], 7),
                mid_geocenter_utc=t[:16],
                early_ingress_utc=early[:16],
                late_egress_utc=late[:16],
                mid_low_offset_min=round((lo[i] - center[i]) * 1440, 1),
                mid_high_offset_min=round((hi[i] - center[i]) * 1440, 1),
                nearest_b_hours=round(bg[i], 2),
                nearest_c_hours=round(cg[i], 2),
                clear_4h=int(min(bg[i], cg[i]) > 4),
            )
        )
    write("clock1438.csv", table)
    print(len(table), sum(r["clear_4h"] for r in table))
    print(next(r for r in table if r["clear_4h"]))


if __name__ == "__main__":
    main()
