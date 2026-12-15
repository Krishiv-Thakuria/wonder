"""Check for real exposures when a footprint had no QLP light curve."""

from io import BytesIO
from zipfile import ZipFile
import time
from hashlib import sha256
import requests
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from planeextra import where, read, write, Path


def fetch(k, s):
    ra, dec = where[k]
    path = Path(f"edge{k}_{s}.fits")
    if not path.exists():
        time.sleep(6)
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            params=dict(ra=ra, dec=dec, x=13, y=13, units="px", sector=s),
            timeout=240,
        )
        print(k, s, r.status_code, len(r.content))
        if not r.content.startswith(b"PK"):
            print(r.text[:100])
            return
        with ZipFile(BytesIO(r.content)) as z:
            names = [f for f in z.namelist() if f.endswith(".fits")]
            if len(names) != 1:
                print(names)
                return
            binary = z.read(names[0])
            assert binary.startswith(b"SIMPLE")
            path.write_bytes(binary)
    return path


if __name__ == "__main__":
    results = []
    for f in read("planexfiles.csv"):
        if f["sha"] != "missing":
            continue
        k, s = f["tic"], int(f["sector"])
        try:
            path = fetch(k, s)
            if not path:
                continue
            a = fits.getdata(path, 1)
            img = a["FLUX"]
            near = img[:, 4:9, 4:9]
            ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
            print(
                k,
                s,
                img.shape,
                np.nanmedian(near),
                fits.getheader(path, 1).get("1CRV5P"),
                fits.getheader(path, 1).get("2CRV5P"),
            )
            h = fits.getheader(path, 1)
            x, y = WCS(fits.getheader(path, 2)).all_world2pix([where[k]], 0)[0]
            col = h["1CRV5P"] + x
            row = h["2CRV5P"] + y
            margin = min(col - 44, 2093 - col, row, 2049 - row)
            results.append(
                dict(
                    tic=k,
                    sector=s,
                    sha=sha256(path.read_bytes()).hexdigest(),
                    n=len(a),
                    valid=ok.sum(),
                    finite=np.sum(np.isfinite(near).all((1, 2)) & ok),
                    col=col,
                    row=row,
                    margin=margin,
                    vicinity_median=np.nanmedian(near[ok]),
                )
            )
        except Exception as ex:
            print(str(ex)[:140])
    if results:
        write("planeedges.csv", results)
