"""Find other stars on the TESS image of CM Dra using Gaia positions."""

import requests, time
from pathlib import Path
import numpy as np, csv


def get(release):
    f = Path(f"cmfield{release}.csv")
    if not f.exists():
        query = f"""SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,phot_g_mean_mag,phot_rp_mean_mag,phot_bp_mean_mag,ruwe
FROM gaiadr{release}.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',248.57053,57.17048,0.033))"""
        time.sleep(2)
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(request="doQuery", lang="ADQL", format="csv", query=query),
            timeout=100,
        )
        r.raise_for_status()
        assert "ra,dec" in r.text[:120].lower() and len(r.content) < 3000000
        f.write_bytes(r.content)
    return list(csv.DictReader(f.open()))


def coords(r, year):
    k = year - float(r["ref_epoch"])
    dec = float(r["dec"])
    return float(r["ra"]) + k * float(r["pmra"] or 0) / (
        3600000 * np.cos(np.deg2rad(dec))
    ), dec + k * float(r["pmdec"] or 0) / 3600000


if __name__ == "__main__":
    for rel in (3, 4):
        a = get(rel)
        main = min(a, key=lambda r: float(r["phot_g_mean_mag"] or 99))
        ra, dec = coords(main, 2024.75)
        print(len(a), ra, dec)
        for r in sorted(a, key=lambda r: float(r["phot_g_mean_mag"] or 99)):
            x, y = coords(r, 2024.75)
            offset = (x - ra) * np.cos(np.deg2rad(dec)) * 3600, (y - dec) * 3600
            if np.hypot(*offset) < 70:
                print(
                    r["source_id"],
                    *np.round(offset, 2),
                    r["phot_g_mean_mag"],
                    r["phot_rp_mean_mag"],
                    r["pmra"],
                )
