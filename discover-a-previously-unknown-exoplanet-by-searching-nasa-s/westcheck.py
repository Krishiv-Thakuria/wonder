"""Compare the two competing period assignments on sector 38."""

from pathlib import Path
import requests
from hipqlp import fits, np, check
import time

trials = [
    (13.02183, 1603.865),
    (13.02183, 1607.49),
    (13.04068422748, 1603.897120848),
    (13.00298355777, 1607.512120848),
]


def get():
    k = f"{187463816:016d}"
    f = f"hlsp_qlp_tess_ffi_s0038-{k}_tess_v01_llc.fits"
    dest = Path(f)
    parts = "/".join(k[i : i + 4] for i in range(0, 16, 4))
    path = f"qlp/s0038/{parts}/{f}"
    for url in [
        "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/" + path,
        "https://archive.stsci.edu/hlsps/" + path,
    ]:
        if dest.exists():
            break
        try:
            r = requests.get(url, timeout=240)
            if r.content.startswith(b"SIMPLE"):
                dest.write_bytes(r.content)
        except requests.RequestException:
            time.sleep(3)
    return dest


if __name__ == "__main__":
    a = fits.getdata(get(), 1)
    for name in [
        "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
        "SAP_FLUX",
    ]:
        t, y = a["TIME"], a[name].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
        for p, e in trials:
            z = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, 0.225)
            print(name, p, e, z.round(1))
