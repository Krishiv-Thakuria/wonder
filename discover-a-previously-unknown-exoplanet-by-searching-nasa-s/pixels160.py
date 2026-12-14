from pathlib import Path
import requests, time
from glob import glob

for f in sorted(glob("*-0000000160191930-*_lc.fits")):
    name = f.replace("_lc.fits", "_tp.fits")
    if Path(name).exists():
        continue
    url = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/" + name
    r = requests.get(url, timeout=300)
    print(name, r.status_code, len(r.content), flush=True)
    if r.content.startswith(b"SIMPLE"):
        Path(name).write_bytes(r.content)
    time.sleep(1)
