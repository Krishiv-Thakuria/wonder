"""Shared archive readers. Cached files and derived tables have separate homes."""
from pathlib import Path
import os
import time
import io
import zipfile

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS

DATA = Path(os.environ.get("NGC_DATA", "data"))
OUT = Path("results")
DATA.mkdir(exist_ok=True, parents=True)
OUT.mkdir(exist_ok=True)
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
POSITIONS = {21: (100.2477083, 9.9959167), 56: (100.4715, 9.8464722)}
GAIA_COLS = "Source,RA_ICRS,DE_ICRS,Gmag,RPmag,BPmag,VarFlag,Plx,pmRA,pmDE,RUWE"
TESSCUT = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def get(name, url, magic=None, pause=2):
    """Stream a public file once. Throttle sequential requests, retry with backoff."""
    path = DATA / name
    if path.exists():
        return path
    if os.environ.get("NGC_OFFLINE") == "1":
        raise FileNotFoundError(f"Offline cache miss for {name}")
    tmp = path.with_suffix(path.suffix + ".part")
    for attempt in range(4):
        try:
            print("Retrieving", name, flush=True)
            time.sleep(pause)
            with requests.get(url, stream=True, timeout=(40, 240)) as r:
                r.raise_for_status()
                with tmp.open("wb") as f:
                    for block in r.iter_content(1024**2):
                        f.write(block)
            with tmp.open("rb") as f:
                start = f.read(4096)
                if magic is not None and not start.startswith(magic):
                    raise ValueError(f"Unexpected file type for {name}")
                if b"#INFO\tError" in start or b"#INFO Error" in start:
                    raise ValueError(f"Catalog error for {name}")
            return tmp.replace(path)
        except (requests.RequestException, ValueError) as exc:
            tmp.unlink(missing_ok=True)
            if attempt == 3:
                raise
            print("Will retry", exc, flush=True)
            time.sleep(10 * 2**attempt)


def asu(path):
    # Keep large source IDs exact. First two non-comment rows after header give units and rules.
    return pd.read_csv(path, comment="#", sep="\t", dtype=str, keep_default_na=False
                       ).iloc[2:].apply(lambda s: s.str.strip()).reset_index(drop=True)


def members():
    table = asu(get("flac", VIZ + "?-source=J/A%2bA/670/A37/table3&-out.max=unlimited"
                    "&-out.add=_RAJ,_DEJ", b"#"))
    m = table[table.samp.str.contains("c")].copy()
    assert len(m) == 2257, "Unexpected member count"
    return m.rename(columns={"_RAJ2000": "ra", "_DEJ2000": "dec"}).astype(
        {"ra": float, "dec": float, "Seq": int}).set_index("Seq")


def gaia(name, ra, dec, radius=150):
    path = get(f"ga{name}", VIZ + f"?-source=I/355/gaiadr3&-c={ra}%20%2B{dec}&-c.rs={radius}"
               f"&-out={GAIA_COLS}&-out.max=5000", b"#")
    q = asu(path)
    for col in q.columns.difference(["Source", "VarFlag"]):
        q[col] = pd.to_numeric(q[col], errors="coerce")
    q["distance_as"] = 3600 * np.hypot(np.cos(np.deg2rad(dec))*(q.RA_ICRS-ra), q.DE_ICRS-dec)
    return q.sort_values("distance_as").reset_index(drop=True)


def tess(n, sector, pos=None, size=13):
    """Read pixel data only. Return sky-subtracted cube, local WCS and background."""
    ra, dec = POSITIONS[n] if pos is None else pos
    url = TESSCUT + f"?ra={ra}&dec={dec}&y={size}&x={size}&units=px&sector={sector}"
    path = get(f"mon{n}_{sector}.zip", url, b"PK", pause=5)
    with zipfile.ZipFile(path) as z:
        names = [s for s in z.namelist() if s.endswith(".fits")]
        assert len(names) == 1, names
        with fits.open(io.BytesIO(z.read(names[0]))) as h:
            assert h[0].header["SECTOR"] == sector
            w = WCS(h[2].header)
            x, y = map(float, w.world_to_pixel_values(ra, dec))
            d = h[1].data
            t = d["TIME"].astype(float)
            a = d["FLUX"].astype(float)
            ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(a).all((1, 2))
            if sector == 111:
                # Freeze the partial-sector window available at the time of the search.
                ok &= (t >= 4377.92) & (t <= 4390.352)
            a, t = a[ok], t[ok]
    yy, xx = np.indices(a.shape[1:])
    r = np.hypot(xx-x, yy-y)
    q = np.median(a, axis=0)
    dark = (q < np.percentile(q, 30)) & (r > 2.3)
    sky = np.median(a[:, dark], axis=1)
    return t, a - sky[:, None, None], r, x, y, w, sky
