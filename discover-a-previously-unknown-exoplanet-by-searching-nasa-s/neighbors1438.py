"""Catalog checks for a competing eclipsing source and additional space coverage."""

import requests, json, numpy as np, csv
from pathlib import Path
from measure import write


def tic():
    path = Path("cone1438.json")
    if not path.exists():
        payload = {
            "service": "Mast.Catalogs.Tic.Cone",
            "params": {"ra": 280.923772, "dec": 74.93784, "radius": 0.035},
            "format": "json",
            "pagesize": 300,
            "page": 1,
        }
        r = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(payload)},
            timeout=90,
        )
        r.raise_for_status()
        assert "data" in r.json()
        path.write_bytes(r.content)
    rows = json.loads(path.read_text())["data"]
    v = next(q for q in rows if int(q["ID"]) == 229650439)
    out = []
    for q in rows:
        if q["Tmag"] is None:
            continue
        x = 3600 * (q["ra"] - v["ra"]) * np.cos(np.radians(v["dec"]))
        y = 3600 * (q["dec"] - v["dec"])
        ratio = 10 ** (-0.4 * (q["Tmag"] - v["Tmag"]))
        out.append(
            dict(
                tic=q["ID"],
                gaia=q.get("GAIA"),
                east=x,
                north=y,
                separation=np.hypot(x, y),
                tmag=q["Tmag"],
                flux_ratio=ratio,
                required_loss=107e-6 / ratio,
            )
        )
    out.sort(key=lambda q: q["separation"])
    write("neighbors1438.csv", out)
    print(
        "TIC",
        len(out),
        [
            (
                q["tic"],
                round(q["separation"], 1),
                round(q["tmag"], 2),
                round(q["required_loss"], 3),
            )
            for q in out[:6]
        ],
    )


def gaia():
    for name, x, y in [
        ("control", 207.453977, -63.504977),
        ("TOI1438", 280.923772, 74.93784),
    ]:
        r = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "I/358/veb",
                "-c": f"{x} {y}",
                "-c.rs": 150,
                "-out.max": 200,
            },
            timeout=90,
        )
        r.raise_for_status()
        assert "#Column" in r.text and "RA_ICRS" in r.text
        print(
            "Gaia EB",
            name,
            [
                line.split()[0]
                for line in r.text.splitlines()
                if line.strip() and line.split()[0].isdigit()
            ],
        )


def cheops():
    url = "https://cheops-webapp-pg.obsuksprd2.unige.ch/search"
    for name, x, y in [("HD209458", 330.795, 18.884), ("TOI1438", 280.9238, 74.9376)]:
        r = requests.get(
            url,
            params={
                "limit": 10,
                "sort": "{}",
                "filters": json.dumps({"pos": dict(ra=x, dec=y, radius=0.06)}),
            },
            timeout=50,
        )
        print(
            "CHEOPS",
            name,
            r.status_code,
            "HD_209458" in r.text if r.ok else r.text[:80],
        )


if __name__ == "__main__":
    for fun in (tic, cheops, gaia):
        try:
            fun()
        except Exception as ex:
            print(fun.__name__, str(ex)[:200], flush=True)
