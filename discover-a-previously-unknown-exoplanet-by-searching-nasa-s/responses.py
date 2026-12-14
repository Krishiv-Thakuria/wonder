"""Retrieve local bounding grid of MAST detector responses."""

from pathlib import Path
from astropy.io import fits
import re, requests, time
import numpy as np


def responses(f):
    with fits.open(f) as h:
        s, c, d = [h[0].header[k] for k in ["SECTOR", "CAMERA", "CCD"]]
        x, y = [
            h[2].header[f"CRVAL{i}P"] + h[2].header[f"CRPIX{i}"] - 1 for i in (1, 2)
        ]
    root = f"https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s000{1 if s < 4 else 4}/cam{c}_ccd{d}/"
    idx = Path(f"grid{s}.html")
    if not idx.exists():
        r = requests.get(root, timeout=45)
        r.raise_for_status()
        idx.write_bytes(r.content)
    grid = {
        (int(col), int(row)): name
        for name, row, col in re.findall(
            'href="([^"]+-row([0-9]+)-col([0-9]+).fits)"', idx.read_text()
        )
    }

    def bracket(a, i):
        lo = max(k[i] for k in grid if k[i] <= a)
        hi = min(k[i] for k in grid if k[i] > a)
        return [(lo, (hi - a) / (hi - lo)), (hi, (a - lo) / (hi - lo))]

    arr = 0
    for col, u in bracket(x, 0):
        for row, v in bracket(y, 1):
            name = grid[col, row]
            if not Path(name).exists():
                time.sleep(0.4)
                r = requests.get(root + name, timeout=45)
                r.raise_for_status()
                Path(name).write_bytes(r.content)
            arr = arr + u * v * fits.getdata(name)
    return arr


if __name__ == "__main__":
    for f in sorted(Path(".").glob("*146282666*tp.fits")):
        a = responses(f)
        print(f, a.shape, np.unravel_index(np.argmax(a), a.shape), flush=True)
