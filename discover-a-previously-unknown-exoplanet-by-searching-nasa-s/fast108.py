"""Use original short cadence files to resolve the shape of early events."""

from pixel108 import np, fits, P, E, D
from pathlib import Path
import requests, time


def load():
    base = "https://archive.stsci.edu/missions/kepler/lightcurves/0095/009573539/"
    files = Path(__file__).with_name("short108.txt").read_text().splitlines()
    for i in [1, 8, 11, 4, 0, 7, 10, 3, 2, 5, 6, 9, 12]:
        path = Path(files[i])
        if not path.exists():
            time.sleep(1)
            r = requests.get(base + path.name, timeout=240)
            r.raise_for_status()
            assert r.content.startswith(b"SIMPLE")
            path.write_bytes(r.content)
        h = fits.getdata(path, 1)
        t = h["TIME"]
        print(path.name, round(np.nanmin(t), 1), round(np.nanmax(t), 1), flush=True)
        for n in range(-6, -1):
            dt = t - E - n * P
            if not np.any(abs(dt) < D / 2):
                continue
            for key in ["SAP_FLUX", "PDCSAP_FLUX"]:
                y = h[key].astype(float)
                m = (h["SAP_QUALITY"] == 0) & np.isfinite(dt + y) & (abs(dt) < 0.55)
                m &= (
                    abs(
                        (t - 129.09371 + 10.04556377 / 2) % 10.04556377
                        - 10.04556377 / 2
                    )
                    > 0.135
                )
                x, v = dt[m], y[m]
                mid = abs(x) < D / 2
                side = abs(x) > 0.15
                if min(sum(mid), sum(side & (x < 0)), sum(side & (x > 0))) < 100:
                    continue
                for deg in [1, 2]:
                    trend = np.polyval(np.polyfit(x[side], v[side], deg), x)
                    dep = 1e6 * (1 - v / trend)
                    bins = [
                        np.mean(dep[(x >= b) & (x < b + D / 4)])
                        for b in np.arange(-4, 4) * D / 4
                    ]
                    print(
                        n,
                        key,
                        deg,
                        sum(mid),
                        round(dep[mid].mean(), 1),
                        round(np.median(dep[mid]), 1),
                        np.round(bins),
                        flush=True,
                    )


if __name__ == "__main__":
    load()
