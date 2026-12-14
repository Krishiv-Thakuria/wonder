"""Public TESS full-frame cutouts centered on TIC 237204346 for a comparison to the postage stamps."""

from cut1438 import np, fits, Path, requests, ZipFile, BytesIO, time
from fold6257 import opts
import sys


def request(s):
    p = Path(f"cut6257_{s}.fits")
    if not p.exists():
        time.sleep(4)
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            params={
                "ra": 293.32347912,
                "dec": 76.92169774,
                "x": 11,
                "y": 11,
                "units": "px",
                "sector": s,
            },
            timeout=250,
        )
        r.raise_for_status()
        if not r.content.startswith(b"PK"):
            raise ValueError(r.text[:90])
        with ZipFile(BytesIO(r.content)) as files:
            names = [v for v in files.namelist() if v.endswith(".fits")]
            assert len(names) == 1
            data = files.read(names[0])
            with fits.open(BytesIO(data)) as h:
                assert h[0].header["SECTOR"] == s and len(h[1].data) > 100
            p.write_bytes(data)
    with fits.open(p) as h:
        x = h[1].data
        b = np.nanmedian(x["FLUX"], axis=0)
        print(
            s,
            len(x),
            round(float(b[5, 5]), 2),
            round(float(np.nanmedian(b)), 2),
            round(float(np.nanmax(b)), 2),
            np.unravel_index(np.nanargmax(b), b.shape),
            flush=True,
        )
    return p


if __name__ == "__main__":
    for s in [int(k) for k in sys.argv[1:]] or opts:
        try:
            request(s)
        except Exception as ex:
            print(s, type(ex).__name__, str(ex)[:100], flush=True)
