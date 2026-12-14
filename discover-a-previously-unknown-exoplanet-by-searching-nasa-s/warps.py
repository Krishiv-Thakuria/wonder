"""Retrieve PS1 individual exposure cutouts for the two fields with time coverage."""

from ps1checks import requests, Path, rows, base, phase, write, np, time
from astropy.table import Table
from astropy.io import fits
from astropy.time import Time
from io import BytesIO
import sys

url = "https://ps1images.stsci.edu/cgi-bin/"
folder = Path("warps")


def source(host):
    sid = rows(base / ("neighbors" + host + ".csv"))[1]["gaia"]
    return next(r for r in rows("gaia_ps1.csv") if r["source_id"] == sid)


def inventory():
    out = []
    for host in ["6257", "1438", "1630"]:
        s = source(host)
        f = Path("warps" + host + ".txt")
        if not f.exists():
            time.sleep(4)
            r = requests.get(
                url + "ps1filenames.py",
                params=dict(ra=s["ra"], dec=s["dec"], filters="grizy", type="warp"),
                timeout=90,
            )
            r.raise_for_status()
            f.write_text(r.text)
        a = Table.read(f, format="ascii")
        # Approximate only. Filename MJD is near the start in UTC.
        times = Time(a["mjd"], format="mjd", scale="utc").tai.mjd + 22.5 / 86400
        t, dt, inside, fraction = phase(host, s, [dict(obsTime=v) for v in times])
        for i, q in enumerate(a):
            assert q["type"] == "warp" and q["filename"].endswith("/" + q["shortname"])
            out.append(
                dict(
                    toi=host,
                    band=q["filter"],
                    start=q["mjd"],
                    offset_hours=round(dt[i], 5),
                    inside=int(inside[i]),
                    fraction=round(fraction[i], 5),
                    badflag=int(q["badflag"]),
                    file=q["filename"],
                )
            )
        print(host, len(a), inside.sum(), round(min(abs(dt)), 3), flush=True)
    write("warplist.csv", out)
    return out


def filename(r):
    return folder / Path(r["file"]).name


def selected(a):
    return sorted(
        [
            r
            for r in a
            if r["toi"] in ["1630", "1438"]
            and r["band"] in ("izy" if r["toi"] == "1630" else "iy")
        ],
        key=lambda r: (
            -float(r["fraction"]),
            -int(r["toi"]),
            r["band"],
            float(r["start"]),
        ),
    )


def fetch(r):
    f = filename(r)
    if f.exists():
        return
    s = source(r["toi"])
    time.sleep(4)
    res = requests.get(
        url + "fitscut.cgi",
        params=dict(ra=s["ra"], dec=s["dec"], red=r["file"], size=520, format="fits"),
        timeout=85,
    )
    res.raise_for_status()
    with fits.open(BytesIO(res.content)) as hd:
        h = hd[0].header
        assert h["TIMESYS"] == "TAI"
        assert abs(h["MJD-OBS"] - float(r["start"])) < 0.002
        assert h["FPA.FILTER"][0] == r["band"]
        assert hd[0].data.shape == (520, 520)
    f.write_bytes(res.content)


if __name__ == "__main__":
    if "--inventory" in sys.argv:
        a = inventory()
    else:
        a = rows(base / "warplist.csv")
    if "--fetch" in sys.argv:
        folder.mkdir(exist_ok=True)
        for i, r in enumerate(selected(a)):
            try:
                fetch(r)
                print(i, r["toi"], r["band"], r["start"], flush=True)
            except (
                AssertionError,
                KeyError,
                OSError,
                ValueError,
                requests.RequestException,
            ) as e:
                print("retry", i, r["file"], type(e).__name__, str(e)[:100], flush=True)
