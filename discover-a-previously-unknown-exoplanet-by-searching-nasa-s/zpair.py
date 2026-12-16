"""Check the published Palomar exposure pairs in the ZTF reference-subtracted images."""

import hashlib
import time

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import median_abs_deviation as mad

from beatlist import Path, read, write

base = Path(__file__).resolve().parent


def fetch(s, r):
    f = r["filefracday"]
    path = Path("sub" + r["tag"])
    path.mkdir(exist_ok=True)
    dest = path / (f + ".fits")
    if not dest.exists():
        stem = f"ztf_{f}_{int(r['field']):06d}_{r['filtercode']}_c{int(r['ccdid']):02d}_o_q{r['qid']}_scimrefdiffimg.fits.fz"
        url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{f[:4]}/{f[4:8]}/{f[8:]}/{stem}"
        time.sleep(2.5)
        q = s.get(
            url,
            params={
                "center": f"{float(r['in_ra'])},{float(r['in_dec'])}",
                "size": "90arcsec",
                "gzip": "false",
            },
            timeout=70,
        )
        q.raise_for_status()
        assert q.content.startswith(b"SIMPLE") and len(q.content) < 300000
        dest.write_bytes(q.content)
    return dest


def examine(r, path):
    a, h = fits.getdata(path, header=True)
    # Position of the faint star, including approximate proper motion
    pm = (19.353, 30.544) if r["tag"] == "6257" else (-0.881, -2.330)
    years = (float(r["bjd"]) - 388.5) / 365.25
    ra, dec = float(r["in_ra"]), float(r["in_dec"])
    x, y = WCS(h).all_world2pix(
        ra + years * pm[0] / 3.6e6 / np.cos(np.deg2rad(dec)),
        dec + years * pm[1] / 3.6e6,
        0,
    )
    i, j = np.indices(a.shape)
    rad = np.hypot(j - x, i - y)
    assert min(rad.ravel()) < 1 and 35 < x < 55 and 35 < y < 55
    b = np.nanmedian(a)
    sig = mad(a[np.isfinite(a)], scale="normal")
    extreme = (a < b - 40 * max(sig, 1e-4)) | ~np.isfinite(a)
    core = rad < 2
    bad = np.mean(extreme[core])
    ok = not np.any(extreme[core])
    return {
        "tag": r["tag"],
        "file": r["filefracday"],
        "role": r["role"],
        "pair": r["pair"],
        "band": r["filtercode"],
        "x": x,
        "y": y,
        "sky": b,
        "sig": sig,
        "minval": np.nanmin(a),
        "center": np.nanmedian(a[core]),
        "core_mad": mad(a[core], nan_policy="omit"),
        "fraction": bad,
        "clear": int(ok),
        "sha": hashlib.sha256(path.read_bytes()).hexdigest(),
    }


def run():
    rows = read(base / "zpair.csv")
    out = []
    fail = 0
    with requests.Session() as s:
        for r in rows:
            try:
                v = examine(r, fetch(s, r))
                out.append(v)
                print(
                    len(out),
                    r["tag"],
                    v["file"],
                    v["clear"],
                    round(v["fraction"], 2),
                    flush=True,
                )
                fail = 0
            except (
                requests.RequestException,
                ValueError,
                AssertionError,
                OSError,
            ) as e:
                print("retry", r["filefracday"], str(e)[:95], flush=True)
                fail += 1
                if fail >= 5:
                    raise
                time.sleep(8)
    write("zpair_status.csv", out)
    print("done", len(rows), len(out), sum(v["clear"] for v in out))


if __name__ == "__main__":
    run()
