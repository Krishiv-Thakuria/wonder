"""Retrieve pixel data, response calibrations and catalog controls for four earlier signals."""

import re
from hashlib import sha256

import requests
from astropy.io import fits

from beatfetch import get
from beatlist import Path, read, write

base = Path(__file__).parent
leads = read(base / "kepleads.csv")
root = "https://stpubdata.s3.amazonaws.com/"
calibration = "https://archive.stsci.edu/missions/kepler/fpc/prf/"


def photos(k):
    return sorted(Path(".").glob(f"kplr{int(k):09d}-*_lpd-targ.fits.gz"))


def pixels(s, v):
    k = int(v["kic"])
    prefix = f"kepler/public/target_pixel_files/{str(k).zfill(9)[:4]}/{k:09d}/"
    if len(photos(k)) != 18:
        listing = get(s, root + "?list-type=2&prefix=" + prefix).decode()
        files = sorted(set(re.findall(f"kplr{k:09d}-[0-9]+_lpd-targ.fits.gz", listing)))
        assert len(files) == 18
        for f in files:
            if not Path(f).exists():
                data = get(s, root + prefix + f)
                assert data[:2] == b"\x1f\x8b"
                Path(f).write_bytes(data)
                print(f, len(data), flush=True)
    rows = []
    for f in photos(k):
        hdr = fits.getheader(f, 0)
        assert int(hdr["KEPLERID"]) == k
        key = "%02d.%d" % (hdr["MODULE"], hdr["OUTPUT"])
        rows.append(
            dict(
                kic=k,
                q=hdr["QUARTER"],
                channel=key,
                ra=hdr["RA_OBJ"],
                dec=hdr["DEC_OBJ"],
                file=f.name,
                sha=sha256(f.read_bytes()).hexdigest(),
            )
        )
    assert sorted(r["q"] for r in rows) == list(range(18))
    return rows


def response(s, key):
    name = f"kplr{key}_2011265_prf.fits"
    f = Path(name)
    if not f.exists():
        data = get(s, calibration + name)
        assert data.startswith(b"SIMPLE")
        f.write_bytes(data)
        print(name, len(data), flush=True)
    return dict(channel=key, file=name, sha=sha256(f.read_bytes()).hexdigest())


def fetch():
    rows = []
    products = []
    with requests.Session() as s:
        for v in leads:
            z = pixels(s, v)
            rows += z
            for key in sorted({r["channel"] for r in z}):
                products.append(response(s, key))
    write("kestfiles.csv", rows)
    write("kestprf.csv", products)


def gaia():
    coords = []
    for v in leads:
        f = photos(v["kic"])[0]
        h = fits.getheader(f, 0)
        coords.append(
            f"1=contains(point('ICRS',ra,dec),circle('ICRS',{h['RA_OBJ']},{h['DEC_OBJ']},0.009))"
        )
    q = (
        "select source_id,ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,parallax,ruwe,non_single_star,phot_variable_flag from gaiadr3.gaia_source where "
        + " or ".join(coords)
    )
    z = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(query=q, request="doQuery", format="csv", lang="ADQL"),
        timeout=120,
    )
    z.raise_for_status()
    assert z.text.startswith("source_id")
    Path("kestgaia.csv").write_bytes(z.content)
    print("Gaia", len(read("kestgaia.csv")))


def notices():
    from beatlist import columns
    from beattce import fetch as tces

    tces("kepleads.csv", "kepleadtce.csv", "four_")
    q = (
        f"select {columns} from cumulative where kepid in ("
        + ",".join(v["kic"] for v in leads)
        + ")"
    )
    r = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params=dict(query=q, format="csv"),
        timeout=100,
    )
    r.raise_for_status()
    assert r.text.startswith("kepid")
    Path("kestkoi.csv").write_bytes(r.content)


if __name__ == "__main__":
    fetch()
    gaia()
    notices()
