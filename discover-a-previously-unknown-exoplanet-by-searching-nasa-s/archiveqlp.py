"""Find earlier sky coverage and retrieve available public QLP photometry."""

from pathlib import Path
import requests, time, sys


def retrieve(k, ra, dec):
    ep = "https://mast.stsci.edu/tesscut/api/v0.1/sector"
    path = Path(str(k) + "_sky.json")
    if not path.exists():
        r = requests.get(ep, params={"ra": ra, "dec": dec}, timeout=35)
        r.raise_for_status()
        path.write_bytes(r.content)
    import json

    rows = json.loads(path.read_text())["results"]
    sectors = sorted(set(int(r["sector"]) for r in rows if int(r["sector"]) < 98))
    print(k, sectors, flush=True)
    id = f"{int(k):016d}"
    for s in sectors:
        name = f"hlsp_qlp_tess_ffi_s{s:04d}-{id}_tess_v01_llc.fits"
        if Path(name).exists():
            continue
        dirs = "/".join(id[i : i + 4] for i in range(0, 16, 4))
        url = f"https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/qlp/s{s:04d}/{dirs}/{name}"
        time.sleep(1.5)
        r = requests.get(url, timeout=240)
        print(s, r.status_code, len(r.content), flush=True)
        if r.content.startswith(b"SIMPLE"):
            Path(name).write_bytes(r.content)


if __name__ == "__main__":
    for line in Path(sys.argv[1]).read_text().splitlines():
        k, ra, dec = line.split()
        try:
            retrieve(k, ra, dec)
        except Exception as ex:
            print(k, ex)
