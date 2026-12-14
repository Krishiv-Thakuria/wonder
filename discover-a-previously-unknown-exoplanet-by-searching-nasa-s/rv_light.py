"""Retrieve public QLP products."""

from pathlib import Path
import requests, time

tic = "0000000178170409"
for s in [3, 4, 30, 31, 97, 105, 106, 107]:
    name = f"hlsp_qlp_tess_ffi_s{s:04d}-{tic}_tess_v01_llc.fits"
    if Path(name).exists():
        continue
    url = f"https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/qlp/s{s:04d}/0000/0001/7817/0409/{name}"
    r = requests.get(url, timeout=50)
    print(s, r.status_code, len(r.content), flush=True)
    if r.content.startswith(b"SIMPLE"):
        Path(name).write_bytes(r.content)
    time.sleep(1)
