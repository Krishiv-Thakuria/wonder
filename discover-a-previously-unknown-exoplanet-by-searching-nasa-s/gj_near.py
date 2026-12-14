"""Look for simultaneous features in QLP data of neighbors selected by proximity."""

from gjlight import np, Path, fits, check
import requests, time, csv
from io import BytesIO


def get(k, s):
    id = f"{k:016d}"
    name = f"hlsp_qlp_tess_ffi_s{s:04d}-{id}_tess_v01_llc.fits"
    if not Path(name).exists():
        time.sleep(2)
        dirs = "/".join(id[j : j + 4] for j in range(0, 16, 4))
        url = f"https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/qlp/s{s:04d}/{dirs}/{name}"
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        assert fits.getheader(BytesIO(r.content))["SECTOR"] == s
        Path(name).write_bytes(r.content)
    return name


if __name__ == "__main__":
    r = next(csv.DictReader(open("gj_pairs.csv")))
    p, e, d = map(float, (r["p"], r["epoch"], r["width"]))
    for k in [374029463, 374029512, 11338039, 11337625, 11337500, 11337216, 11337140]:
        for s in [58, 86]:
            try:
                name = get(k, s)
                h = fits.getheader(name)
                a = fits.getdata(name, 1)
                t = a["TIME"]
                print(k, s, h["CAMERA"], h["CCD"], end=" ")
                for col in ["DET_FLUX", "SAP_FLUX"]:
                    y = a[col].astype(float)
                    ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
                    v = 1e6 * (y[ok] / np.median(y[ok]) - 1)
                    print(col, check(t[ok], v, p, e, d).round(1), end=" ")
                print(flush=True)
            except Exception as ex:
                print(k, s, str(ex)[:100], flush=True)
