"""Test archived HARPS leads on later DACE nights when available."""

import requests, time, json, sys
import numpy as np
from pathlib import Path

targets = {
    "HD36152": 24.52,
    "HD297396": 4.27,
    "GJ3148": 11.13,
    "GJ361": 28.96,
    "GJ1126": 22.36,
    "GJ3648": 7.51,
    "HD31822": 5.89,
    "HD85725": 1.93,
    "GJ9322": 47.33,
    "GJ9255": 1.34,
    "HD197197": 18.70,
    "HD176354": 67.50,
    "HD218504": 32.74,
    "HD114853": 74.52,
    "HD32564": 2.56,
}


def fetch(star):
    path = Path(star + ".json")
    if not path.exists():
        time.sleep(3)
        url = (
            "https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/"
            + star
            + "/timeseries/radial-velocities"
        )
        r = requests.get(
            url,
            headers={"Accept": "application/json"},
            params={"limit": 10000, "filters": "{}", "sort": "{}"},
            timeout=60,
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    d = {
        p["variableName"]: next(
            (np.array(v) for k, v in p.items() if k.endswith("Values") and v), []
        )
        for p in json.loads(path.read_text())["parameters"]
    }
    return d


if __name__ == "__main__":
    from collections import Counter

    for star in targets:
        try:
            d = fetch(star)
            print(
                star,
                len(d["rv"]),
                round(max(d["rjd"])),
                Counter(d["instrument_name"]).most_common(6),
                flush=True,
            )
        except Exception as exc:
            print(star, str(exc)[:90], flush=True)
