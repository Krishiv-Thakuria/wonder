"""Retrieve only K2 long cadence products. Validate identity, campaign and time units."""

from twosky import read, base, write, Path, requests
from astropy.io import fits
from io import BytesIO
import numpy as np
import time, sys, hashlib


def name(k, c):
    return Path("curves", f"ktwo{k}-c{c:02d}_llc.fits")


def examine(k, c):
    assert k.isdecimal() and len(k) == 9 and c in [5, 6, 16, 17, 18]
    dest = name(k, c)
    u = f"https://archive.stsci.edu/missions/k2/lightcurves/c{c}/{k[:4]}00000/{k[4:6]}000/{dest.name}"
    if dest.exists():
        data = dest.read_bytes()
    else:
        time.sleep(4)
        r = requests.get(u, timeout=80)
        r.raise_for_status()
        data = r.content
    with fits.open(BytesIO(data)) as hd:
        assert hd[0].header["KEPLERID"] == int(k) and hd[0].header["CAMPAIGN"] == c
        assert hd[1].header["BJDREFI"] == 2454833
        a = hd[1].data
        valid = (a["SAP_QUALITY"] == 0) & np.isfinite(
            a["PDCSAP_FLUX"] + a["SAP_FLUX"] + a["TIME"]
        )
        good = int(valid.sum())
    if not dest.exists():
        dest.write_bytes(data)
    return dict(
        epic=k,
        campaign=c,
        good=good,
        size=len(data),
        sha256=hashlib.sha256(data).hexdigest(),
        url=u,
    )


if __name__ == "__main__":
    Path("curves").mkdir(exist_ok=True)
    rows = read(
        Path("twohosts.csv") if "--local" in sys.argv else base / "twohosts.csv"
    )
    files = []
    for row in rows:
        for c in map(int, row["campaigns"].split()):
            k = row["epic"]
            try:
                s = examine(k, c)
                print(len(files), k, c, s["good"], flush=True)
            except (
                requests.RequestException,
                ValueError,
                OSError,
                AssertionError,
                KeyError,
            ) as e:
                print("retry", k, c, type(e).__name__, str(e)[:110], flush=True)
                continue
            files.append(s)
        if files:
            write("twofiles.csv", files)
    print("K2", len(files), sum(r["good"] for r in files))
