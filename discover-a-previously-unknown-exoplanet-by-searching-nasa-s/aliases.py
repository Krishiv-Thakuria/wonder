import requests, pathlib, csv, numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

p = pathlib.Path("positions.tsv")
if not p.exists():
    r = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/636/A74/list&-out.max=5000&-out=Name,RAJ2000,DEJ2000,SpType,Teff&Nrv=%3E50",
        timeout=30,
    )
    r.raise_for_status()
    p.write_bytes(r.content)
coords = {}
for l in p.read_text().splitlines():
    a = l.split("\t")
    if len(a) == 5 and a[1].strip()[:1].isdigit():
        coords[a[0].strip()] = a[1:3]
stars = list(csv.DictReader(open("velocity.csv")))
cat = list(csv.DictReader(open("rvps.csv")))
sky = SkyCoord(
    [float(r["ra"]) for r in cat], [float(r["dec"]) for r in cat], unit="deg"
)
for row in stars:
    k = row["star"]
    row["near"] = ""
    row["alias"] = ""
    if k not in coords:
        row["near"] = "no position"
        continue
    ra, dec = coords[k]
    pos = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
    matches = np.where(pos.separation(sky).arcsec < 60)[0]
    row["near"] = "; ".join(
        cat[i]["pl_name"] + " " + cat[i]["pl_orbper"] for i in matches
    )
    for i in matches:
        try:
            p = float(cat[i]["pl_orbper"])
        except ValueError:
            continue
        if abs(p / float(row["P"]) - 1) < 0.02:
            row["alias"] = cat[i]["pl_name"]
with open("crossmatch.csv", "w") as f:
    w = csv.DictWriter(f, fieldnames=stars[0], lineterminator="\n")
    w.writeheader()
    w.writerows(stars)
print(len(stars), sum(bool(r["alias"]) for r in stars))
for r in [r for r in stars if not r["alias"]][:13]:
    print(
        r["star"],
        *[
            round(float(r[k]), 3)
            for k in ["P", "power", "K", "test_cor", "test_scale", "alt_cor"]
        ],
        r["near"][:38],
    )
