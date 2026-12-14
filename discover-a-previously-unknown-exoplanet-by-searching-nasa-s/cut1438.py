"""Extract a target aperture in public TESSCut sectors with no catalog light curve."""

from rv1438 import np, P, E, Path, requests
from hipqlp import check, fits
from zipfile import ZipFile
from io import BytesIO
import time


def fetch(s):
    path = Path(f"cut1438_{s}.fits")
    if not path.exists():
        time.sleep(2)
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            params={
                "ra": 280.92378,
                "dec": 74.93758,
                "x": 15,
                "y": 15,
                "units": "px",
                "sector": s,
            },
            timeout=300,
        )
        print(s, r.status_code, len(r.content), flush=True)
        if not r.content.startswith(b"PK"):
            print(r.text[:120])
            return
        with ZipFile(BytesIO(r.content)) as z:
            for f in z.namelist():
                if f.endswith(".fits"):
                    binary = z.read(f)
                    assert binary.startswith(b"SIMPLE")
                    path.write_bytes(binary)
                    break
    if not path.exists():
        return
    a = fits.getdata(path, 1)
    t = a["TIME"]
    raw = a["FLUX"].astype(float)
    ok = (a["QUALITY"] == 0) & np.isfinite(t)
    t, raw = t[ok], raw[ok]
    y, x = np.indices(raw.shape[1:])
    R = np.hypot(x - 7, y - 7)
    v = raw - np.nanmedian(raw[:, R > 5], axis=1)[:, None, None]
    for rad in [1.6, 2.5, 3.5]:
        z = v[:, R < rad].sum(1)
        good = np.isfinite(z) & (z > 0)
        if sum(good) < 200:
            continue
        for p, e, d in [
            (P, E, 0.07),
            (5.1396666, 3641.839847, 0.04),
            (9.4280902, 3632.101735, 0.06),
        ]:
            m = good.copy()
            for other, epoch in [(5.1396666, 3641.839847), (9.4280902, 3632.101735)]:
                if other != p:
                    m &= abs((t - epoch + other / 2) % other - other / 2) > 0.10
            dep = check(t[m], 1e6 * (z[m] / np.median(z[m]) - 1), p, e, d)
            print(s, rad, p, len(dep), dep[:, 1].round(1), flush=True)


if __name__ == "__main__":
    for s in [22, 52]:
        try:
            fetch(s)
        except Exception as ex:
            print(str(ex)[:120])
