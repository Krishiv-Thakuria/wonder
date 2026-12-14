"""Original Kepler short-cadence photometry for KIC 10130039."""

import requests, re, time
from pathlib import Path

base = "https://archive.stsci.edu/missions/kepler/lightcurves/0101/010130039/"
if __name__ == "__main__":
    r = requests.get(base, timeout=60)
    r.raise_for_status()
    names = sorted(set(re.findall("kplr010130039-[0-9]+_slc.fits", r.text)))
    print(len(names), flush=True)
    for name in names:
        if Path(name).exists():
            continue
        time.sleep(1)
        r = requests.get(base + name, timeout=90)
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        Path(name).write_bytes(r.content)
        print(name, len(r.content), flush=True)
