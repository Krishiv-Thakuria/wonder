"""Check the ESO observation archive for public spectra near the main leads."""

import requests, time
from pathlib import Path

for k, ra, dec in [
    ("146282666", 35.988214, -34.109436),
    ("160191930", 27.19116, -46.856461),
    ("484", 284.39433, 46.249121),
]:
    q = f"""SELECT TOP 500 dp_id,target,ra,dec,instrument,dp_type,mjd_obs,exposure,release_date,prog_id,prog_title FROM dbo.raw WHERE ra BETWEEN {ra-.02} AND {ra+.02} AND dec BETWEEN {dec-.015} AND {dec+.015} AND dp_cat='SCIENCE'"""
    try:
        r = requests.get(
            "https://archive.eso.org/tap_obs/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=90,
        )
        print(k, r.status_code, len(r.text.splitlines()), r.text[:425], flush=True)
        if r.ok and "dp_id" in r.text[:120].lower():
            Path(f"eso{k}.csv").write_bytes(r.content)
    except Exception as e:
        print(str(e)[:120])
    time.sleep(2)
