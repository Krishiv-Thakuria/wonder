import requests, re, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

base = "https://archive.stsci.edu/missions/kepler/target_pixel_files/0095/009573539/"


def get(name):
    if Path(name).exists():
        return
    time.sleep(0.7)
    r = requests.get(base + name, timeout=240)
    r.raise_for_status()
    if r.content[:2] != b"\x1f\x8b":
        raise ValueError(name)
    Path(name).write_bytes(r.content)
    print(name, len(r.content), flush=True)


if __name__ == "__main__":
    html = requests.get(base, timeout=120).text
    names = sorted(set(re.findall("kplr009573539-[0-9]+_lpd-targ.fits.gz", html)))
    with ThreadPoolExecutor(1) as pool:
        list(pool.map(get, names))
