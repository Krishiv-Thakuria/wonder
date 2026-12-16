"""Separate CM Dra checks in sectors outside the main experiment. Keep S56 reserved."""

from cmdra import read, base, collect, cache, Path, sys, load, np, write
from astropy.io import fits
import requests, hashlib, time


def filename(s):
    assert s != 56
    return next(
        r["name"] for r in read(base / "cmdra_files.csv") if int(r["sector"]) == s
    )


def qlp():
    from extras54 import get

    f = get(199574208, 15)
    print(f, hashlib.sha256(Path(f).read_bytes()).hexdigest())


def pixels(s, include_reserve=False):
    if include_reserve and s == 56:
        # Only after the sector 56 test is complete and committed.
        assert (base / "CMRESERVE.md").is_file()
        lc = next(
            r["name"] for r in read(base / "cmdra_files.csv") if int(r["sector"]) == s
        )
    else:
        lc = filename(s)
    name = lc.replace("s_lc.fits", "s_tp.fits")
    file = Path(name)
    if not file.exists():
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04}/0000/0001/9957/4208/{name}"
        time.sleep(3)
        q = requests.get(url, timeout=180)
        q.raise_for_status()
        assert q.content.startswith(b"SIMPLE") and 1.0e6 < len(q.content) < 200.0e6
        tag = q.headers.get("ETag", "").strip('"')
        if len(tag) == 32:
            assert hashlib.md5(q.content).hexdigest() == tag
        file.write_bytes(q.content)
    print(file, hashlib.sha256(file.read_bytes()).hexdigest(), flush=True)
    return file


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        try:
            if arg == "15":
                qlp()
            elif arg == "86":
                cache.mkdir(exist_ok=True)
                print(collect(filename(86)), flush=True)
            else:
                pixels(int(arg.removesuffix("tp")))
        except (requests.RequestException, OSError, ValueError) as err:
            print("retry", arg, str(err)[:150], flush=True)
