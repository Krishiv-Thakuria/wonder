"""Find CM Dra coverage in the MEarth northern target indexes, ZTF and Gaia."""

from cmspan import np, depth
from cmwindow import source, write, ep, pb
from pathlib import Path
import requests, csv, hashlib, time, re
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.utils import iers
import astropy.units as u

iers.conf.auto_download = False

r0, d0 = 248.57558060807455, 57.16757381763237
mra, mdec = -1.113797052, 1.180977042
cs = np.cos(np.deg2rad(d0))


def distance(ra, dec, t):
    return np.hypot((ra - r0) * cs * 3600 - mra * t, (dec - d0) * 3600 - mdec * t)


def get(f, url):
    file = Path(f)
    if not file.is_file():
        time.sleep(6)
        x = requests.get(url, timeout=240)
        x.raise_for_status()
        assert 1000 < len(x.content) < 15e6
        file.write_bytes(x.content)
    return hashlib.sha256(file.read_bytes()).hexdigest()


def mearth():
    entries = [
        ("mearth_2008-2010.html", "DR2/2008-2010"),
        ("mearth_2010-2011.html", "DR2/2010-2011"),
        ("mearth_file1.txt", "DR11/north2011-2022"),
    ]
    for f, sub in entries:
        url = f"https://lweb.cfa.harvard.edu/MEarth/{sub}/index.html"
        sha = get(f, url)
        pos = []
        for line in Path(f).read_text().splitlines():
            m = re.search(
                r" (\d\d) (\d\d) (\d\d\.\d+) ([+-]\d\d) (\d\d) (\d\d\.\d+)", line
            )
            if m:
                a, b, c, d, e, g = map(float, m.groups())
                ra = (a + b / 60 + c / 3600) * 15
                dec = np.sign(d) * (abs(d) + e / 60 + g / 3600)
                pos.append(float(distance(ra, dec, -16.0)))
        assert len(pos) > 300
        print(sub, len(pos), min(pos), flush=True)
        yield dict(
            instrument="MEarth",
            url=url,
            sha=sha,
            rows=len(pos),
            close=sum(v < 120 for v in pos),
            selected=0,
            nearest=min(pos),
        )


def ztf(info):
    samples = []
    for k in "gri":
        url = (
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+248.573+57.169+0.005&BANDNAME="
            + k
            + "&FORMAT=csv"
        )
        f = f"ztf_{k}.csv"
        sha = get(f, url)
        rows = list(csv.DictReader(open(f)))
        d = np.array(
            [
                distance(
                    float(v["ra"]),
                    float(v["dec"]),
                    (float(v["mjd"]) - 57388.5) / 365.25,
                )
                for v in rows
            ]
        )
        keep = (d < 1.5) & np.array([int(v["catflags"]) == 0 for v in rows])
        info.append(
            dict(
                instrument="ZTF " + k,
                url=url,
                sha=sha,
                rows=len(rows),
                close=sum(d < 1.5),
                selected=sum(keep),
                nearest=d.min(),
            )
        )
        samples.extend(
            dict(
                instrument="ZTF " + k,
                exposure=v["expid"],
                source=v["oid"],
                mjd=float(v["mjd"]),
                exp=float(v["exptime"]),
                sep=z,
                err=float(v["magerr"]),
            )
            for v, z, m in zip(rows, d, keep)
            if m
        )
    obs = EarthLocation.from_geodetic(-116.86 * u.deg, 33.36 * u.deg, 1706 * u.m)
    t = Time(
        [r["mjd"] + r["exp"] / 172800 for r in samples],
        format="mjd",
        scale="utc",
        location=obs,
    )
    dt = t.light_travel_time(SkyCoord(r0, d0, unit="deg"))
    for r, u0 in zip(samples, (t.tdb + dt).jd - 2457000):
        r["btjd"] = u0
    return samples


def run():
    info = list(mearth())
    obs = ztf(info)
    for r in source("cmvisits.csv"):
        if r["k"] == "0" and r["band"] == "g":
            obs.append(
                dict(
                    instrument="Gaia G",
                    exposure=r["transit"],
                    source=r["source"],
                    mjd="",
                    exp=0.0,
                    sep="",
                    err="",
                    btjd=float(r["btjd"]),
                )
            )
    x = np.array([v["btjd"] for v in obs])
    dt = np.array([v["exp"] for v in obs]) / 86400
    t = x[:, None] + dt[:, None] * np.arange(-2, 3) / 5
    for v, sep in zip(obs, abs((x - ep + pb / 4) % (pb / 2) - pb / 4)):
        v["eclipse"] = int(sep < 0.047)
    fits = [("original", source("cmshape.csv")[0])] + [
        (v["key"] + v["ref"], v) for v in source("cmjointbest.csv")
    ]
    for key, r in fits:
        z = depth(t.ravel(), r, h=0.05).sum(0).reshape(t.shape).mean(1)
        alt = depth(t.ravel(), r, h=0.025).sum(0).reshape(t.shape).mean(1)
        print(key, "step change", np.max(abs(z - alt)))
        for v, q in zip(obs, alt):
            v[key] = q
        for name in ["ZTF", "Gaia"]:
            near = [
                v
                for v in obs
                if v["instrument"].startswith(name) and v[key] > 1 and not v["eclipse"]
            ]
            print(
                key,
                name,
                len(near),
                [(round(v["btjd"], 3), round(v[key]), v["err"]) for v in near[:5]],
                flush=True,
            )
    write("cmground.csv", obs)
    write("cmgroundfiles.csv", info)


if __name__ == "__main__":
    run()
