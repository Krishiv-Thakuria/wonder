"""Time and measure the next three independent-date follow-ups in TESS full-frame observations."""

import json
import sys
import time
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

from beatlist import read, write

base = Path(__file__).parent
where = {
    "229747848": (280.326667, 70.290053),
    "462553953": (230.780833, 76.331881),
    "307849973": (128.506583, -66.76855),
}


def schedule():
    results = []
    a = read(base / "planetest.csv")
    choices = sorted(
        [r for r in a if r["sign"] == "1" and r["toi"] not in ("1208", "4572")],
        key=lambda r: -float(r["weak"]),
    )
    assert list(where) == [r["tic"] for r in choices[:3]]
    for r in choices[:3]:
        k = r["tic"]
        ra, dec = where[k]
        directory = Path("extra" + k + ".json")
        if not directory.exists():
            time.sleep(4)
            res = requests.get(
                "https://mast.stsci.edu/tesscut/api/v0.1/sector",
                params={"ra": ra, "dec": dec},
                timeout=120,
            )
            res.raise_for_status()
            directory.write_bytes(res.content)
        listing = {
            int(z["sector"]) for z in json.loads(directory.read_bytes())["results"]
        }
        used = {
            int(q["sector"])
            for tag in ("train", "test")
            for q in read(base / ("planefiles_" + tag + ".csv"))
            if q["tic"] == k
        }
        for s in sorted(listing - used):
            results.append(
                dict(
                    tic=k,
                    toi=r["toi"],
                    sector=s,
                    ra=ra,
                    dec=dec,
                    rank=r["rank"],
                    period=r["period"],
                    epoch=r["epoch"],
                    width=r["width"],
                )
            )
    write("planeextra.csv", results)


def get(k, s):
    code = f"{int(k):016d}"
    name = f"hlsp_qlp_tess_ffi_s{s:04d}-{code}_tess_v01_llc.fits"
    filename = Path(name)
    dirs = "/".join(code[j : j + 4] for j in range(0, 16, 4))
    tail = f"qlp/s{s:04d}/{dirs}/{name}"
    fallback = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/"
    for prefix in ["https://archive.stsci.edu/hlsps/", fallback]:
        if filename.exists():
            break
        time.sleep(4)
        try:
            r = requests.get(prefix + tail, timeout=110)
            r.raise_for_status()
            assert (
                r.content.startswith(b"SIMPLE")
                and fits.getheader(BytesIO(r.content))["SECTOR"] == s
            )
            filename.write_bytes(r.content)
        except (requests.RequestException, OSError, AssertionError) as ex:
            print("unavailable", s, type(ex).__name__, flush=True)
    return filename


def prep():
    files = []
    table = []
    stars = {r["tic"]: r for r in read(base / "planestars.csv")}
    for r in read(base / "planeextra.csv"):
        k, s = r["tic"], int(r["sector"])
        v = stars[k]
        assert s not in {
            int(x.split("-")[1][1:])
            for tag in ("train", "test")
            for x in v[tag].split()
        }
        f = get(k, s)
        a = dict(tic=k, sector=s)
        if not f.exists():
            files.append(dict(**a, name=f.name, sha="missing", n=0))
            continue
        raw = fits.getdata(f, 1)
        corrected = "KSPSAP_FLUX" if "KSPSAP_FLUX" in raw.columns.names else "DET_FLUX"
        t = raw["TIME"].astype(float)
        y = np.column_stack([raw[corrected], raw["SAP_FLUX"]]).astype(float)
        ok = np.isfinite(t + y.sum(1)) & (raw["QUALITY"] == 0)
        for spec in v["masks"].split("|"):
            p, e, h = map(float, spec.split(","))
            ok &= abs((t - e + p / 2) % p - p / 2) > max(0.075, h / 24)
        t, y = t[ok], y[ok]
        files.append(
            dict(**a, name=f.name, sha=sha256(f.read_bytes()).hexdigest(), n=len(t))
        )
        print(k, s, len(t), flush=True)
        if len(t) < 50:
            continue
        y = 1e6 * (y / np.median(y, axis=0) - 1)
        table.extend(dict(**a, t=x, corr=u, raw=w) for x, (u, w) in zip(t, y))
    write("planexfiles.csv", files)
    if table:
        import csv
        import gzip

        with gzip.open("planexdata.csv.gz", "wt") as f:
            z = csv.DictWriter(f, fieldnames=list(table[0]), lineterminator="\n")
            z.writeheader()
            z.writerows(table)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        prep()
    else:
        schedule()
