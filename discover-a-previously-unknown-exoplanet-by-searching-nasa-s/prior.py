import requests
from fetch import fetch

for s in [3, 30, 97]:
    r = requests.get(
        f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh",
        timeout=90,
    )
    r.raise_for_status()
    for line in r.text.splitlines():
        if "-0000000146282666-" in line:
            print(line.split()[-1], flush=True)
            fetch(line.split()[-1])
