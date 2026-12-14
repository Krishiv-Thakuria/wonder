import requests, re, csv
from pathlib import Path

base = "https://archive.stsci.edu"
urls = re.findall(
    'href="([^"]+tcestats.csv)"',
    requests.get(
        base + "/tess/bulk_downloads/bulk_downloads_tce.html", timeout=30
    ).text,
)
for path in urls:
    if not any(
        s in path
        for s in [
            "s0003-s0003",
            "s0030-s0030",
            "s0001-s0096",
            "s0001-s0069",
            "s0001-s0036",
            "s0001-s0039",
            "s0001-s0030",
        ]
    ):
        continue
    file = Path(path.split("/")[-1])
    if not file.exists():
        resp = requests.get(base + path, timeout=120)
        resp.raise_for_status()
        file.write_bytes(resp.content)
    for r in csv.DictReader(l for l in file.open() if not l.startswith("#")):
        if r["ticid"] == "146282666":
            print(file, r["tce_period"], r["tce_depth"], flush=True)
