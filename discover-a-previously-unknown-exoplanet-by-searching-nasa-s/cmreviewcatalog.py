"""Match the Seli et al. catalogs to the published transit windows."""

import csv, requests, hashlib
from pathlib import Path
from cmreview import read as source
from cmreviewcounts import save as write

files = {
    "Table2_flaring_star_catalog.csv": "273e6fbb0a40a51aa00ec84d400ad61c",
    "Table3_flare_catalog.csv": "027115b261503f895f1cee94c0f4246c",
    "Table3_flare_catalog_not_extracted.csv": "0e8f826defa44134c525b365d5725db9",
}


def catalog():
    out = []
    for name, md in files.items():
        loc = Path("review26") / name
        if loc.exists():
            b = loc.read_bytes()
        else:
            r = requests.get(
                "https://zenodo.org/records/14179313/files/" + name + "?download=1",
                timeout=60,
            )
            r.raise_for_status()
            b = r.content
        assert hashlib.md5(b).hexdigest() == md
        a = [
            x
            for x in csv.DictReader(b.decode().splitlines())
            if x["TIC"] == "199574208"
        ]
        print(name, len(a))
        if name.startswith("Table2"):
            count = int(a[0]["num_flares"])
        else:
            out += a
    assert len(out) == count
    return out


def match():
    cat = catalog()
    windows = [
        r
        for r in source("cmforecast.csv")
        if r["key"] == "sap" and r["way"] == "1" and int(r["cycle"]) in [-11, 19]
    ]
    hits = []
    for r in windows:
        s = 26 if int(r["cycle"]) == -11 else 56
        f = [float(z["peak_time"]) for z in cat if int(z["sector"]) == s]
        lo, hi = float(r["first"]), float(r["last"])
        t = min(f, key=lambda t: max(lo - t, t - hi, 0))
        hits.append(
            dict(
                sector=s,
                start=lo,
                end=hi,
                closest=t,
                inside=int(lo <= t <= hi),
                gap_min=1440 * max(lo - t, t - hi, 0),
            )
        )
    write("cmreviewhits.csv", hits)
    (peak,) = [r["closest"] for r in hits if r["inside"]]
    return peak


if __name__ == "__main__":
    print("Peak inside window", match())
