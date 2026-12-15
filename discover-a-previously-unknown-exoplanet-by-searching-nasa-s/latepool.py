"""Select stars observed in two different eras, leaving the earlier light curves untouched."""

from collections import defaultdict
import csv, time, requests, json, sys
from pathlib import Path
import numpy as np
from files109 import catalog
from beatlist import read, write

base = Path(__file__).parent


def population():
    seen = {
        r.split()[0]
        for filename in ["batch.tsv", "additional.tsv", "hosts.txt"]
        for r in (base / filename).read_text().splitlines()
        if r.strip()
    }
    for f in ["ctoi", "toi", "ps"]:
        for r in read(f + ".csv"):
            seen.add(r.get("TIC ID", r.get("tic_id", "")).replace("TIC ", ""))
    for name in list(Path(".").glob("tess*dvr-tcestats.csv")) + list(
        Path(".").glob("tce[0-9]*.csv")
    ):
        with name.open() as f:
            for row in csv.DictReader(l for l in f if not l.startswith("#")):
                seen.add(row["ticid"])
    recent = catalog(range(98, 110))
    pool = {k for k, v in recent.items() if k not in seen and len(v) >= 3}
    past = catalog(range(1, 98), pool)
    pool = {k for k in pool if len(past[k]) >= 3}
    obs = defaultdict(list)
    for sector in range(98, 110):
        with open("cd" + str(sector)) as f:
            for r in csv.DictReader(l for l in f if not l.startswith("#")):
                if r["ticid"] not in pool:
                    continue
                try:
                    x = np.array(
                        [
                            float(r[h])
                            for h in [
                                " tmag",
                                "rrmscdpp00p5",
                                "rrmscdpp01p0",
                                "rrmscdpp02p0",
                                "rrmscdpp06p0",
                            ]
                        ]
                    )
                except ValueError:
                    continue
                if np.all(np.isfinite(x) & (x > 0)):
                    obs[r["ticid"]].append(x)
    out = []
    for k, v in obs.items():
        if len(v) < 3:
            continue
        mag, half, one, two, six = np.median(v, axis=0)
        if not (8 < mag < 16 and one < 4500 and six / two < 1.1):
            continue
        out.append(
            dict(
                tic=k,
                mag=mag,
                half=half,
                one=one,
                two=two,
                six=six,
                search=" ".join(recent[k]),
                hold=" ".join(past[k]),
            )
        )
    out.sort(key=lambda z: int(z["tic"]))
    print("eligible", len(out), "multiple prior", len(pool), flush=True)
    write("latepool.csv", out)


def fetch():
    pool = read("latepool.csv")
    tic = [v["tic"] for v in pool]
    rows = []
    for j in range(0, len(tic), 380):
        ids = tic[j : j + 380]
        path = Path(f"properties{j}.json")
        if not path.exists():
            query = {
                "service": "Mast.Catalogs.Filtered.Tic",
                "params": {
                    "columns": "ID,ra,dec,Tmag,Teff,rad,mass,GAIA,contratio,logg,disposition",
                    "filters": [{"paramName": "ID", "values": ids}],
                },
                "format": "json",
                "pagesize": 500,
                "page": 1,
            }
            time.sleep(6)
            r = requests.post(
                "https://mast.stsci.edu/api/v0/invoke",
                data={"request": json.dumps(query)},
                timeout=260,
            )
            r.raise_for_status()
            data = r.json()
            if not data.get("data"):
                raise ValueError(str(data)[:300])
            path.write_bytes(r.content)
        block = json.loads(path.read_bytes())["data"]
        assert all(str(v["ID"]) in ids for v in block)
        print(j, len(block), flush=True)
        rows.extend(block)
    write("lateprops.csv", rows)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    else:
        population()
