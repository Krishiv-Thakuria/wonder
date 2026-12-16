"""MIT QLP full-frame light curves for all observed paired dates, excluding S56."""

from pathlib import Path
import requests, time, hashlib
from astropy.io import fits
from cmwindow import np, write

sectors = [15, 16, 24, 25, 26, 52, 57, 58, 59, 76, 78, 79, 82, 83, 84, 85, 86]


def raw(s):
    assert s in sectors
    version = 2 if s in [76, 78, 79] else 1
    f = Path(f"hlsp_qlp_tess_ffi_s{s:04d}-0000000199574208_tess_v{version:02}_llc.fits")
    if not f.exists():
        time.sleep(3)
        r = requests.get(
            f"https://archive.stsci.edu/hlsps/qlp/s{s:04d}/0000/0001/9957/4208/{f.name}",
            timeout=90,
        )
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE") and len(r.content) < 15.0e6
        f.write_bytes(r.content)
    with fits.open(f) as h:
        assert h[0].header["SECTOR"] == s
        a = h[1].data
        t = a["TIME"].astype(float)
        alt = "DET_FLUX" if "DET_FLUX" in a.columns.names else "KSPSAP_FLUX"
        y = np.column_stack([a[col] for col in ["SAP_FLUX", alt]]).astype(float)
        delta = np.median(np.diff(t))
        exp = min([30.0, 10.0, 200 / 60], key=lambda v: abs(delta * 1440 - v))
        good = np.isfinite(t) & np.isfinite(y).all(1) & (a["QUALITY"] == 0)
        t = t[good]
        y = y[good]
        y = (y / np.median(y, axis=0) - 1) * 1.0e6
    info = dict(
        sector=s,
        file=f.name,
        sha=hashlib.sha256(f.read_bytes()).hexdigest(),
        n=len(t),
        minutes=exp,
        product=alt,
    )
    return t, y, exp, info


if __name__ == "__main__":
    out = []
    for s in sectors:
        *_, info = raw(s)
        out.append(info)
        print(s, info["n"], info["product"], flush=True)
    write("cmfull.csv", out)
