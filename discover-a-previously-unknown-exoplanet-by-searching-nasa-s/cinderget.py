"""Sector 81 detector data for TIC 1911836812. Do not fetch the earlier visit here."""

from emberbridge import base, Path, read, write
import json, requests, hashlib, io
from astropy.io import fits
from neighbors1438 import tic

target = 1911836812
name = "tess2024196212429-s0081-0000001911836812-0276-s_tp.fits"
url = (
    "https://stpubdata.s3.amazonaws.com/tess/public/tid/s0081/0000/0019/1183/6812/"
    + name
)


def get():
    f = Path(name)
    if not f.exists():
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        with fits.open(io.BytesIO(r.content)) as fd:
            assert fd[0].header["TICID"] == target and fd[0].header["SECTOR"] == 81
        f.write_bytes(r.content)
    print(hashlib.sha256(f.read_bytes()).hexdigest(), flush=True)
    tab = Path("cinderstars.csv")
    if not tab.exists() and not (base / tab).exists():
        tic(target, 291.859347066035, 10.119452335623, 0.01, "cinder")
        fields = ["ID", "ra", "dec", "Tmag", "pmRA", "pmDEC", "plx", "Teff", "GAIA"]
        rows = json.loads(Path("conecinder.json").read_text())["data"]
        stars = [
            {k: q.get(k) for k in fields}
            for q in rows
            if q.get("Tmag") and q["Tmag"] < 18.5
        ]
        stars.sort(key=lambda v: v["Tmag"])
        write(tab, stars)
    return read(tab if tab.exists() else base / tab)


if __name__ == "__main__":
    stars = get()
    print(len(stars))
    for v in stars[:8]:
        print(v["ID"], v["Tmag"], v["ra"], v["dec"])
