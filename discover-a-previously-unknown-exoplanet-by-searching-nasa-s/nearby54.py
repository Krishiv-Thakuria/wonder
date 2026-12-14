"""Gaia DR3 field search at the coordinates of three machine-selected sequences."""

from math import cos, radians, hypot
from extras_source import points
from astropy.io import fits
from measure import write
from pathlib import Path
import csv, time, requests


def find(k):
    f = points(k)[0][0]
    header = fits.getheader(f)
    x, y = header["RA_OBJ"], header["DEC_OBJ"]
    url = "https://gea.esac.esa.int/tap-server/tap/sync"
    q = f"""SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec,ruwe,non_single_star,radial_velocity,radial_velocity_error
    FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.04))"""
    raw = Path("dr3_" + k + ".csv")
    if not raw.exists():
        time.sleep(3)
        r = requests.get(
            url,
            params=dict(request="doQuery", lang="ADQL", format="csv", query=q),
            timeout=100,
        )
        r.raise_for_status()
        assert "ra,dec" in r.text[:120].lower()
        raw.write_bytes(r.content)
    rows = []
    for row in csv.DictReader(raw.open()):
        dx = (float(row["ra"]) - x) * cos(radians(y)) * 3600
        dy = (float(row["dec"]) - y) * 3600
        rows.append(dict(tic=k, sep=hypot(dx, dy), east=dx, north=dy, **row))
    rows.sort(key=lambda r: r["sep"])
    for r in rows[:6]:
        print(
            k,
            round(r["sep"], 1),
            r["source_id"],
            r["phot_g_mean_mag"],
            r["bp_rp"],
            r["parallax"],
            r["ruwe"],
            flush=True,
        )
    return rows


if __name__ == "__main__":
    rows = []
    for k in ["237204346", "317597583", "293954617"]:
        rows.extend(find(k))
    write("nearby54.csv", rows)
