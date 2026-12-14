"""Download the nearest measured detector response for each TOI-1438 sector."""

from tpf1438 import names
from motion import fits, np, WCS
from pathlib import Path
from scipy.ndimage import map_coordinates
import time, re, requests


def response(name, center=(280.923772, 74.93784)):
    h = fits.getheader(name)
    a = fits.getheader(name, 2)
    cam, ccd = h["CAMERA"], h["CCD"]
    x, y = WCS(a).all_world2pix(*center, 0)
    if "CRVAL1P" in a:
        col, row = x + a["CRVAL1P"], y + a["CRVAL2P"]
    else:
        b = fits.getheader(name, 1)
        col, row = x + b["1CRV4P"], y + b["2CRV4P"]
    part = f"cam{cam}_ccd{ccd}"
    base = f"https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/{part}/"
    index = Path(part + ".html")
    if not index.exists():
        time.sleep(1)
        r = requests.get(base, timeout=100)
        r.raise_for_status()
        assert "row0001" in r.text
        index.write_text(r.text)

    def distance(s):
        i, j = map(int, re.search(r"row(\d+)-col(\d+)", s).groups())
        return (i - row) ** 2 + (j - col) ** 2

    f = min(
        re.findall('href="(tess[0-9][a-zA-Z0-9.-]+fits)"', index.read_text()),
        key=distance,
    )
    if not Path(f).exists():
        time.sleep(1)
        r = requests.get(base + f, timeout=100)
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        Path(f).write_bytes(r.content)
    z = fits.getdata(f)
    assert z.shape == (117, 117)
    return z


def model(z, dx, dy):
    return map_coordinates(z, [58 + dy * 9, 58 + dx * 9], order=1, mode="constant")


if __name__ == "__main__":
    for f in sorted(names()):
        try:
            z = response(f)
            print(
                f.split("-")[1],
                z.sum(),
                np.unravel_index(z.argmax(), z.shape),
                flush=True,
            )
        except Exception as e:
            print("error", f, str(e), flush=True)
