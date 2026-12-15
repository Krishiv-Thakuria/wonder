"""Crossmatch repeat fast observations with measured Gaia colors in the TIC."""

import csv
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import requests

from measure import write

fields = "ID ra dec GAIA plx e_plx GAIAmag gaiabp gaiarp Tmag Teff contratio disposition objType".split()
base = Path(__file__).resolve().parent


def pool():
    by_tic = defaultdict(dict)
    for f in sorted(Path("fastlists").glob("all_targets_20s_S*_v*.csv")):
        sector = int(re.search("_S([0-9]+)_", f.name)[1])
        if not 27 <= sector <= 109:
            continue
        with f.open() as h:
            for r in csv.DictReader(line for line in h if not line.startswith("#")):
                k = str(int(r["TICID"]))
                by_tic[k][sector] = float(r["Tmag"])
    rows = []
    for k, visits in by_tic.items():
        if min(visits) + 10 > max(visits):
            continue
        mag = np.median(list(visits.values()))
        if not 10.5 <= mag <= 17.7:
            continue
        rows.append(
            dict(tic=k, mag=float(mag), sectors=" ".join(map(str, sorted(visits))))
        )
    return sorted(rows, key=lambda r: int(r["tic"]))


def properties(rows):
    root = Path("ticbatch")
    root.mkdir(exist_ok=True)
    out = {}
    for start in range(0, len(rows), 380):
        ids = [r["tic"] for r in rows[start : start + 380]]
        f = root / f"props{start}.json"
        if not f.exists():
            q = {
                "service": "Mast.Catalogs.Filtered.Tic",
                "params": {
                    "columns": ",".join(fields),
                    "filters": [{"paramName": "ID", "values": ids}],
                },
                "format": "json",
                "pagesize": 500,
                "page": 1,
            }
            for delay in (8, 35, 90):
                time.sleep(delay)
                try:
                    response = requests.post(
                        "https://mast.stsci.edu/api/v0/invoke",
                        data={"request": json.dumps(q)},
                        timeout=180,
                    )
                    response.raise_for_status()
                    v = response.json()["data"]
                    assert len(v) > 0
                    f.write_text(
                        json.dumps(
                            {str(x["ID"]): {h: x.get(h) for h in fields} for x in v},
                            separators=(",", ":"),
                        )
                    )
                    break
                except (
                    requests.RequestException,
                    KeyError,
                    ValueError,
                    AssertionError,
                ) as exc:
                    print(start, "retry", str(exc)[:88], flush=True)
        vals = json.loads(f.read_text())
        assert set(vals) <= set(ids)
        out.update(vals)
        print(start, len(vals), flush=True)
    return out


def choose(rows, props):
    out = []
    for r in rows:
        z = props.get(r["tic"])
        if not z or z["disposition"] or z["objType"] != "STAR":
            continue
        try:
            plx, err, g, bp, rp, t = [
                float(z[k])
                for k in ("plx", "e_plx", "GAIAmag", "gaiabp", "gaiarp", "Tmag")
            ]
        except (ValueError, TypeError):
            continue
        if not (
            plx > 2.25
            and err > 0
            and plx / err > 10
            and g < 17.8
            and -0.95 < bp - rp < 1.45
        ):
            continue
        M = g + 5 * np.log10(plx) - 10
        if M <= max(8.3, 9.6 + 3.35 * (bp - rp)):
            continue
        visits = list(map(int, r["sectors"].split()))
        out.append(
            dict(
                **r,
                ra=z["ra"],
                dec=z["dec"],
                gaia=z["GAIA"],
                parallax=plx,
                snr=plx / err,
                G=g,
                color=bp - rp,
                absG=M,
                T=t,
                contam=z["contratio"],
                search=max(visits),
                hold=min(visits),
            )
        )
    return sorted(out, key=lambda r: r["T"])


def run():
    path = Path("emberprops.json")
    if not Path("fastlists").exists():
        with (base / "emberpool.csv").open() as f:
            rows = list(csv.DictReader(f))
        props = json.loads((base / path).read_text())
    else:
        assert Path("emberlists.csv").exists()
        rows = pool()
        print("pool", len(rows), flush=True)
        write("emberpool.csv", rows)
        props = properties(rows)
        path.write_text(json.dumps(props, sort_keys=True, separators=(",", ":")))
    out = choose(rows, props)
    print(
        "available",
        len(props),
        "candidate stars",
        len(out),
        "brighter than 16",
        sum(v["T"] < 16 for v in out),
        flush=True,
    )
    write("emberstars.csv", out)


if __name__ == "__main__":
    if "--watch" in sys.argv:
        while not Path("emberlists.csv").exists():
            time.sleep(20)
    run()
