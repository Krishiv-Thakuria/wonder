"""Extract close matches only, from Furlan et al. (2017), VizieR J/AJ/153/71/table8."""

import csv
from hashlib import sha256
from pathlib import Path

import requests

from beatlist import read, write

url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/153/71/table8&-out.max=5000"

if __name__ == "__main__":
    f = Path("furlan8.tsv")
    if not f.exists():
        a = requests.get(url, timeout=100)
        a.raise_for_status()
        assert "DKmag" in a.text
        f.write_bytes(a.content)
    data = [
        line for line in f.read_text().splitlines() if line and not line.startswith("#")
    ]
    tab = list(csv.DictReader([data[0]] + data[3:], delimiter="\t"))
    print(len(tab), sha256("\n".join(data).encode()).hexdigest())
    assert len(tab) > 1600
    kois = {int(r["kepoi_name"][1:6]) for r in read("kestkoi.csv")}
    fields = "KOI m_KOI Nobs Sep PA Dimag DJmag DHmag DKmag".split()
    write(
        "kestao.csv",
        [{k: r[k].strip() for k in fields} for r in tab if int(r["KOI"]) in kois],
    )
