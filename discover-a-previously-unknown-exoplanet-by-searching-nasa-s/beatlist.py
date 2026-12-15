"""Use a known planet's sinusoidal timing variations to predict companion periods."""

from collections import defaultdict
from pathlib import Path
import csv
import requests
import sys

columns = "kepid,kepoi_name,kepler_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_disposition,koi_srad,koi_smass,koi_steff,koi_kepmag"


def sources():
    for path, base, params in [
        (
            "koi.csv",
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            {"query": "select " + columns + " from cumulative", "format": "csv"},
        ),
        (
            "table5.tsv",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            {"-source": "J/ApJS/225/9/table5", "-out.all": "1", "-out.max": 500},
        ),
    ]:
        r = requests.get(base, params=params, timeout=80)
        r.raise_for_status()
        Path(path).write_bytes(r.content)


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def bands(p, s, e):
    # sigma is linearized in the frequency of the TTV, with a 1% floor.
    for j in (2, 3, 4):
        for loc in ("inner", "outer"):
            a, b = (j, j - 1) if loc == "inner" else (j - 1, j)
            for side in (-1, 1):
                f = (a / p + side / s) / b
                df = 3 * max(e / s, 0.01) / (b * s)
                if f - df <= 1 / 140 or f + df >= 1 / 0.4:
                    continue
                yield dict(
                    which=loc,
                    j=j,
                    side=side,
                    period=1 / f,
                    lo=1 / (f + df),
                    hi=1 / (f - df),
                )


def get():
    koi = read("koi.csv")
    byname = {r["kepoi_name"]: r for r in koi}
    bystar = defaultdict(list)
    for r in koi:
        bystar[r["kepid"]].append(r)
    with open("table5.tsv") as g:
        rows = list(
            csv.DictReader([l for l in g if l[0] != "#" and l.strip()], delimiter="\t")
        )[2:]
    assert len(rows) == 266 and len(koi) > 9400
    timed = {}
    for r in rows:
        name = "K" + r["KOI"].strip().zfill(8)
        if r["Model"] == "Cos" and name in byname and r["N"].strip():
            timed[name] = dict(
                cycle=float(r["Per2"]),
                unc=float(r["e_Per2"].strip() or 0),
                amp=float(r["Amp"]),
                n=int(r["N"].strip() or 0),
            )
    tests = {}
    controls = {}
    valid = lambda r: r["koi_disposition"] != "FALSE POSITIVE"
    for name, q in timed.items():
        k = byname[name]
        if not valid(k):
            continue
        star = k["kepid"]
        p = float(k["koi_period"])
        s, e = q["cycle"], q["unc"]
        if p >= 60 or q["n"] < 13 or not 0 < e <= s / 4:
            continue
        others = [r for r in bystar[star] if valid(r) and r != k]
        item = dict(kic=star, anchor=name, label=k["kepler_name"], p=p, **q)
        if not others:
            tests[star] = dict(**item, hidden="", hidden_p="", distance="")
            continue
        for r in others:
            h = float(r["koi_period"])
            if not 0.4 < h < 140:
                continue
            dist = min(
                abs(1 / v["period"] - 1 / h) / (1 / v["lo"] - 1 / v["period"])
                for v in bands(p, s, e)
            )
            if dist > 1:
                continue
            alt = dict(**item, hidden=r["kepoi_name"], hidden_p=h, distance=dist)
            if star not in controls or dist < controls[star]["distance"]:
                controls[star] = alt
    systems = [g[star] for g in (controls, tests) for star in sorted(g, key=int)]
    masks = []
    periods = []
    for r in systems:
        for x in bystar[r["kic"]]:
            if x["kepoi_name"] == r["hidden"]:
                continue
            width = float(x["koi_duration"] or 12) / 24
            a = timed.get(x["kepoi_name"], {}).get("amp", 0) / 1440
            # Cover early and late transits, including tilted fitted ephemerides.
            masks.append(
                dict(
                    kic=r["kic"],
                    name=x["kepoi_name"],
                    p=x["koi_period"],
                    t=x["koi_time0bk"],
                    half=max(1.15 * width, 0.8 * width + 2.5 * a),
                )
            )
        for v in bands(r["p"], r["cycle"], r["unc"]):
            periods.append(dict(kic=r["kic"], anchor=r["anchor"], **v))
    write("beatstars.csv", systems)
    write("beatmasks.csv", masks)
    write("beatbands.csv", periods)
    print(
        len(tests),
        "singles",
        len(controls),
        "positive controls",
        len(masks),
        "masks",
        len(periods),
        "bands",
    )
    print("tightly predicted", sum(r["distance"] < 1 / 3 for r in controls.values()))


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        sources()
    get()
