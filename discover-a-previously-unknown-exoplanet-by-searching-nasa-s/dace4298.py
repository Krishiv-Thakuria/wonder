"""Search public CHEOPS and radial velocity holdings by coordinate and HD designation."""

import requests, json, time
from pathlib import Path

for label, url, filters in [
    (
        "cheops",
        "https://cheops-webapp-pg.obsuksprd2.unige.ch/search",
        {"pos": {"ra": 35.988214, "dec": -34.109436, "radius": 0.02}},
    ),
    (
        "rv",
        "https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/HD14989/timeseries/radial-velocities",
        {},
    ),
]:
    try:
        r = requests.get(
            url,
            headers={"Accept": "application/json"},
            params=dict(limit=500, filters=json.dumps(filters), sort="{}"),
            timeout=180,
        )
        print(label, r.status_code, r.text[:240], flush=True)
        if r.ok and r.json():
            Path(label + "4298.json").write_bytes(r.content)
    except Exception as e:
        print(str(e)[:140], flush=True)
    time.sleep(3)
