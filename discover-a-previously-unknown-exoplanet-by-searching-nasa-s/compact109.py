"""Store only a small extracted series from each public two-minute TESS file."""

from choose109 import Path, base, read, write, sector
from astropy.io import fits
from io import BytesIO
import numpy as np
import requests, sys, time, hashlib, re

cache = Path("compact109")


def unpack(name, b):
    with fits.open(BytesIO(b), memmap=False) as hd:
        h = hd[0].header
        assert int(name.split("-")[2]) == h["TICID"] and sector(name) == h["SECTOR"]
        a = hd[1].data
        good = a["QUALITY"] == 0
        t = a["TIME"].astype(float)
        y = np.column_stack([a[k].astype(float) for k in ("PDCSAP_FLUX", "SAP_FLUX")])
        good &= np.isfinite(t) & np.isfinite(y).all(1)
        t, y = t[good], y[good]
        if len(t) < 800:
            return np.empty((0, 3))
        assert (np.diff(t) > 0).all()
        y = (y / np.median(y, axis=0) - 1) * 1e6
        # Keep cadences at native resolution. The relative time is float64.
        return np.column_stack((t, y))


def collect(name, local_only=False):
    assert re.fullmatch("tess[0-9]+-s[0-9]{4}-[0-9]{16}-[0-9]+-s_lc[.]fits", name)
    dest = cache / (name + ".npz")
    if not dest.exists():
        sec, k = name.split("-")[1:3]
        if Path(name).exists():
            b = Path(name).read_bytes()
        else:
            assert not local_only, name
            dirs = "/".join(k[j : j + 4] for j in range(0, 16, 4))
            url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{dirs}/{name}"
            time.sleep(3)
            r = requests.get(url, timeout=100)
            r.raise_for_status()
            b = r.content
            tag = r.headers.get("ETag", "").strip('"')
            if re.fullmatch("[0-9a-f]{32}", tag):
                assert hashlib.md5(b).hexdigest() == tag
        series = unpack(name, b)
        tmp = dest.with_suffix(".tmp")
        with tmp.open("wb") as handle:
            np.savez_compressed(
                handle,
                sha=hashlib.sha256(b).hexdigest(),
                t=series[:, 0],
                y=series[:, 1:].astype("f4"),
            )
        tmp.replace(dest)
    with np.load(dest) as h:
        return str(h["sha"]), len(h["t"])


def load(name):
    with np.load(cache / (name + ".npz")) as h:
        return h["t"], h["y"].astype(float)


def get(phase):
    assert phase in ("train", "test")
    cache.mkdir(exist_ok=True)
    rows = read(base / "sample109.csv")
    data = []
    for row in rows:
        for name in row[phase].split():
            try:
                sha, n = collect(name)
                print(row["tic"], sector(name), n, flush=True)
            except (
                requests.RequestException,
                AssertionError,
                OSError,
                ValueError,
            ) as ex:
                print("retry", name, type(ex).__name__, str(ex)[:75], flush=True)
                sha, n = "missing", 0
            data.append(
                dict(
                    tic=row["tic"],
                    sector=sector(name),
                    file=name,
                    sha256=sha,
                    cadences=n,
                )
            )
        write(phase + "files109.csv", data)
        mb = sum(f.stat().st_size for f in cache.glob("*.npz")) / 1e6
        if mb > 1000:
            raise ValueError("Review local cache size before continuing.")
    print(phase, len(data), sum(v["sha256"] == "missing" for v in data), flush=True)


if __name__ == "__main__":
    get(sys.argv[1])
