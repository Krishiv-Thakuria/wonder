"""Look back in PS1 DR2 at stars that could imitate the TESS signals."""

import csv, io, time
import numpy as np
from pathlib import Path
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy import units as u
from measure import write
import requests

base = Path(__file__).parent
hosts = ["6257", "1438", "1630"]


def rows(file):
    with open(file) as src:
        return list(csv.DictReader(src))


def columns(host):
    if host == "6257":
        data = [
            r
            for r in rows(base / "model6257.csv")
            if r["group"] == "combined"
            and r["col"] == "0"
            and r["mode"] == "target"
            and r["converged"] == "1"
        ]
        epoch, dur = "btjd80", "duration"
    if host == "1438":
        data = [r for r in rows(base / "physical1438.csv") if r["success"] == "1"]
        epoch, dur = "btjd400", "hours"
    if host == "1630":
        data = [
            r
            for r in rows(base / "shape1630.csv")
            if r["product"] == "corrected" and r["success"] == "1"
        ]
        epoch, dur = "btjd", "hours"
    assert data[0]["rep"] == "0" and len(data) > 100
    return [
        np.asarray([float(r[key]) for r in data])[:, None]
        for key in ("period", epoch, dur)
    ]


def fetch(ids):
    cache = Path("ps1fields")
    cache.mkdir(exist_ok=True)
    name = cache / "stars.csv"
    if not name.exists():
        q = (
            "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,has_epoch_photometry,ruwe FROM gaiadr3.gaia_source WHERE source_id IN ("
            + ",".join(ids)
            + ")"
        )
        res = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(query=q, request="doQuery", lang="ADQL", format="csv"),
            timeout=90,
        )
        res.raise_for_status()
        assert {r["source_id"] for r in csv.DictReader(io.StringIO(res.text))} == set(
            ids
        )
        name.write_text(res.text)
    stars = sorted(rows(name), key=lambda r: r["source_id"])
    assert set(ids) == {r["source_id"] for r in stars}
    write("gaia_ps1.csv", stars)
    out = {}
    for s in stars:
        key = s["source_id"]
        f = cache / (key + ".csv")
        if not f.exists():
            time.sleep(3)
            res = requests.get(
                "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
                params=dict(ra=s["ra"], dec=s["dec"], radius=1.5 / 3600, pagesize=1000),
                timeout=90,
            )
            res.raise_for_status()
            assert res.text.startswith("objID")
            f.write_text(res.text)
        a = rows(f)
        assert 0 < len(a) < 1000
        out[key] = s, a
    return out


def phase(host, star, obs):
    t = Time([float(r["obsTime"]) for r in obs], format="mjd", scale="tai")
    direction = SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
    delay = direction.cartesian.xyz.value @ get_body_barycentric(
        "earth", t
    ).xyz.to_value(u.au)
    btjd = t.tdb.jd - 2457000 + delay * 499.004784 / 86400
    p, e, d = columns(host)
    offset = 24 * ((btjd - e + p / 2) % p - p / 2)
    in_window = abs(offset) < d / 2
    return btjd, offset[0], in_window[0], in_window[1:].mean(axis=0)


def assess(host, index, entry, star, obs):
    btjd, dt, inside, fraction = phase(host, star, obs)
    pos = SkyCoord(
        [float(r["ra"]) for r in obs], [float(r["dec"]) for r in obs], unit="deg"
    )
    sep = pos.separation(
        SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
    ).arcsec

    def get(k):
        return np.array([float(r[k]) for r in obs])

    m = get("psfFlux")
    err = get("psfFluxErr")
    band = get("filterID").astype(int)
    q = get("psfQfPerfect")
    used = (q > 0.8) & (sep < 0.8) & (err > 0) & (m > 5 * err)
    out = []
    for i, r in enumerate(obs):
        control = used & (band == band[i]) & ~inside & (fraction < 0.05)
        control[i] = False
        ref = np.median(m[control]) if control.sum() >= 3 else np.nan
        loss = 1 - m[i] / ref
        out.append(
            dict(
                toi=host,
                order=index,
                tic=entry["tic"],
                detect=r["detectID"],
                image=r["imageID"],
                band="grizy"[band[i] - 1],
                mjd=r["obsTime"],
                btjd=round(btjd[i], 7),
                hours=round(dt[i], 4),
                nominal=int(inside[i]),
                fraction=round(fraction[i], 4),
                sep=round(sep[i], 4),
                q=round(q[i], 4),
                quality=int(used[i]),
                flux=r["psfFlux"],
                error=r["psfFluxErr"],
                references=int(control.sum()),
                loss=round(loss, 5) if np.isfinite(loss) else "",
                flags=r["infoFlag"],
                flags2=r["infoFlag2"],
            )
        )
    print(
        host,
        index,
        len(obs),
        used.sum(),
        inside.sum(),
        (inside & used).sum(),
        "best coverage",
        round(fraction.max(), 3),
    )
    for a in out:
        if a["quality"] and (a["nominal"] or a["fraction"] > 0.15):
            print(a["band"], a["hours"], a["fraction"], a["references"], a["loss"])
    return out


if __name__ == "__main__":
    fields = {h: rows(base / ("neighbors" + h + ".csv"))[:3] for h in hosts}
    sources = fetch([e["gaia"] for f in fields.values() for e in f])
    allrows = []
    for h, field in fields.items():
        for i, entry in enumerate(field):
            allrows.extend(assess(h, i, entry, *sources[entry["gaia"]]))
    write(
        "ps1checks.csv",
        sorted(allrows, key=lambda r: (r["toi"], r["order"], r["mjd"], r["detect"])),
    )
