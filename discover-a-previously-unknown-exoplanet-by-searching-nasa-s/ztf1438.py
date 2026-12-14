"""Can TIC 1718261084 lose most of its light during TOI-1438's dips?"""

import numpy as np, requests, csv, time
from pathlib import Path
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy import units as u
from astropy.io import fits
from measure import write
from collections import Counter
from rv1438 import P, E
import sys

period, epoch = 2.461786288590368, 2668.781903926076
ra, dec = 280.92003047, 74.93392097


def read(path, url, params):
    f = Path(path)
    if not f.exists():
        r = requests.get(url, params=params, timeout=240)
        r.raise_for_status()
        assert "filefracday" in r.text[:450]
        f.write_bytes(r.content)
    return list(csv.DictReader(f.open()))


def prepare(tag="1438"):
    a = read(
        f"exp{tag}.csv",
        "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
        dict(POS=f"{ra},{dec}", ct="csv"),
    )
    z = read(
        f"ztf{tag}.csv",
        "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
        dict(POS=f"CIRCLE {ra} {dec} 0.00042", FORMAT="csv"),
    )
    cat = {v["filefracday"]: v for v in z if int(v["catflags"]) == 0}
    print("catalog", Counter(v["oid"] for v in z), flush=True)
    t = Time(
        [float(v["obsjd"]) + 0.5 * float(v["exptime"]) / 86400 for v in a],
        format="jd",
        scale="utc",
    )
    r = get_body_barycentric("earth", t).xyz.to_value(u.au)
    btjd = (
        t.tdb.jd
        - 2457000
        + SkyCoord(ra, dec, unit="deg").cartesian.xyz.value @ r * 499.004784 / 86400
    )
    for v, d in zip(a, btjd):
        v["dt"] = ((d - epoch + period / 2) % period - period / 2) * 1440
        v["old"] = ((d - E + P / 2) % P - P / 2) * 1440
        v["bjd"] = d
        v["m"] = (
            float(cat[v["filefracday"]]["mag"]) if v["filefracday"] in cat else np.nan
        )
    return sorted(a, key=lambda v: v["bjd"])


def summarize(a):
    for band in ("zg", "zr", "zi"):
        for name, cond in [
            ("core", lambda x: x < 30),
            ("middle", lambda x: x < 48),
            ("reference", lambda x: x > 120),
        ]:
            b = [r for r in a if r["filtercode"] == band and cond(abs(r["dt"]))]
            m = np.array([r["m"] for r in b])
            print(band, name, len(b), np.isfinite(m).sum(), np.nanmedian(m), flush=True)
    for r in a:
        if abs(r["dt"]) < 30 and np.isfinite(r["m"]):
            print(
                r["filefracday"],
                round(r["dt"], 1),
                round(r["old"], 1),
                r["filtercode"],
                r["m"],
                r["maglimit"],
                flush=True,
            )


def pairs(a, inner=42, outer=135, both=False):
    good = [
        v
        for v in a
        if v["infobits"] == "0"
        and float(v["seeing"]) < 3.5
        and float(v["maglimit"]) > 19.5
    ]
    central = [
        v
        for v in good
        if abs(v["dt"]) <= inner and (not both or abs(v["old"]) <= inner)
    ]
    used = set()
    for v in sorted(central, key=lambda v: abs(v["dt"])):
        b = [
            w
            for w in good
            if abs(w["dt"]) > outer
            and abs(w["old"]) > outer
            and w["filefracday"] not in used
            and all(v[k] == w[k] for k in ("filtercode", "field", "rcid"))
        ]

        def dist(w):
            return sum(
                ((float(v[k]) - float(w[k])) / s) ** 2
                for k, s in [
                    ("seeing", 0.25),
                    ("maglimit", 0.35),
                    ("bjd", 90),
                    ("airmass", 0.25),
                ]
            )

        if not b:
            continue
        w = min(b, key=dist)
        used.add(w["filefracday"])
        yield v, w


def fetch(v):
    f = v["filefracday"]
    stem = f"ztf_{f}_{int(v['field']):06d}_{v['filtercode']}_c{int(v['ccdid']):02d}_o_q{v['qid']}_sciimg.fits"
    path = Path("stamps", f + ".fits")
    if path.exists():
        return path
    url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{f[:4]}/{f[4:8]}/{f[8:]}/{stem}"
    time.sleep(2)
    r = requests.get(
        url,
        params=dict(center=f"{ra},{dec}", size="90arcsec", gzip="false"),
        timeout=110,
    )
    r.raise_for_status()
    assert r.content.startswith(b"SIMPLE")
    path.write_bytes(r.content)
    return path


if __name__ == "__main__":
    a = prepare()
    summarize(a)
    Path("stamps").mkdir(exist_ok=True)
    p = list(pairs(a))
    if "--snapshot" in sys.argv:
        lookup = {v["filefracday"]: v for v in a}
        tab = list(csv.DictReader(Path(__file__).with_name("matched1438.csv").open()))
        p = [
            (lookup[x["filefracday"]], lookup[y["filefracday"]])
            for x, y in zip(tab[::2], tab[1::2])
        ]
    print("pairs", len(p), flush=True)
    write(
        "pairs1438.csv",
        [
            dict(
                pair=i,
                sample=role,
                **{
                    k: v[k]
                    for k in [
                        "filefracday",
                        "filtercode",
                        "bjd",
                        "dt",
                        "old",
                        "m",
                        "maglimit",
                        "seeing",
                        "airmass",
                    ]
                },
            )
            for i, pair in enumerate(p)
            for role, v in zip(("test", "control"), pair)
        ],
    )
    if "--fetch" in sys.argv:
        for i, pair in enumerate(p):
            for v in pair:
                try:
                    print(i, fetch(v), flush=True)
                except Exception as e:
                    print("error", str(e)[:120], flush=True)
