"""Locate dates in the full-frame archive outside of each field's two-minute search."""

from broad_hosts import stars, files
from extended import eligible, split, Path
from astropy.io import fits
from measure import write
import requests, json, time, csv


def targets():
    for row in stars + eligible:
        if row in eligible:
            fs = sum(split(row), [])
        else:
            a, b, c = files(row)
            if min(len(a), len(c)) < 2:
                continue
            fs = a + b + c
        yield row, sorted(fs)


def extra(k, fs):
    used = {int(f.split("-")[1][1:]) for f in fs}
    raw = Path("footprint", k + ".json")
    h = fits.getheader(fs[0])
    x, y = h["RA_OBJ"], h["DEC_OBJ"]
    if not raw.exists():
        time.sleep(4)
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/sector",
            params=dict(ra=round(x, 6), dec=round(y, 6)),
            timeout=45,
        )
        r.raise_for_status()
        assert "results" in r.json()
        raw.write_bytes(r.content)
    allsec = {
        int(v["sector"])
        for v in json.loads(raw.read_text())["results"]
        if int(v["sector"]) <= 107
    }
    return dict(
        tic=k,
        ra=x,
        dec=y,
        spoc_n=len(used),
        covered_n=len(allsec),
        extra_n=len(allsec - used),
        outside_n=len(used - allsec),
        extra=" ".join(map(str, sorted(allsec - used))),
    )


if __name__ == "__main__":
    Path("footprint").mkdir(exist_ok=True)
    out = []
    for r, fs in targets():
        k = r.split()[0]
        try:
            v = extra(k, fs)
            out.append(v)
            print(k, v["extra_n"], flush=True)
            write("sector84.csv", out)
        except Exception as ex:
            print(k, "error", str(ex)[:90], flush=True)
    print(len(out), sum(v["extra_n"] for v in out))
