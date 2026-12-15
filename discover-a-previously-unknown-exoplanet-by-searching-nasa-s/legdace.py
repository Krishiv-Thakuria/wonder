"""One public DACE query per star, retaining only additional instruments.
This fetch does not estimate velocity amplitudes or change any predictions.
"""

import json
import sys
import time
from collections import Counter
from hashlib import sha256
from urllib.parse import quote

import requests

from legorbit import Path, read, write

base = Path(__file__).parent
url = "https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/"


def alias(k):
    return "GJ" + k[2:] if k.startswith("gl") else "HD" + k.upper()


def collect(k):
    name = alias(k)
    out = Path("instruments") / (k + ".csv")
    log = out.with_suffix(".json")
    if out.exists() and log.exists():
        return
    if Path(name + ".json").exists():
        b = Path(name + ".json").read_bytes()
    else:
        time.sleep(8)
        a = requests.get(
            url + quote(name) + "/timeseries/radial-velocities",
            headers={"Accept": "application/json"},
            params={"limit": 10000, "filters": "{}", "sort": "{}"},
            timeout=145,
        )
        a.raise_for_status()
        b = a.content
    d = {
        x["variableName"]: next(
            (v for key, v in x.items() if key.endswith("Values") and v), []
        )
        for x in json.loads(b)["parameters"]
    }
    n = len(d.get("rjd", []))
    if not n:
        raise ValueError("no rows")
    stats = Counter(d["instrument_name"])
    tags = sorted(set(d["target_catname"]))
    fields = [
        "instrument_name",
        "instrument_group",
        "rjd",
        "rv",
        "rv_err",
        "drs_qc",
        "is_latest_drs",
        "source_product_file_ext",
        "rv_extraction_method",
        "ins_mode",
        "pub_reference",
    ]
    records = []
    for i, group in enumerate(d["instrument_group"]):
        if group.upper() in ["HIRES", "APF", "LICK", "HAMILTON"]:
            continue
        r = {f: d[f][i] for f in fields}
        if r["source_product_file_ext"] not in ("POSTDRS_A", "PUB"):
            continue
        if not r["drs_qc"] or not r["is_latest_drs"]:
            continue
        records.append(dict(name=k, **r))
    if records:
        write(out, records)
    else:
        out.write_text("name," + ",".join(fields) + "\n")
    log.write_text(
        json.dumps(
            dict(
                name=k,
                alias=name,
                n=n,
                tags="|".join(str(t) for t in tags),
                used=len(records),
                sha=sha256(b).hexdigest(),
                instruments=str(dict(stats)),
            )
        )
    )
    print(k, n, len(records), stats.most_common(3), flush=True)


def run():
    Path("instruments").mkdir(exist_ok=True)
    names = [r["name"] for r in read(base / "legstars.csv")]
    if len(sys.argv) > 1:
        names = sys.argv[1:]
    for k in names:
        assert k in {r["name"] for r in read(base / "legstars.csv")}
        try:
            collect(k)
        except (
            KeyError,
            ValueError,
            IndexError,
            TypeError,
            requests.RequestException,
        ) as err:
            print("check", k, type(err).__name__, str(err)[:150], flush=True)
    details = [
        json.loads(p.read_text()) for p in sorted(Path("instruments").glob("*.json"))
    ]
    if details:
        write("leginstruments.csv", details)
    print(len(details), "targets", sum(r["used"] for r in details), "other exposures")


if __name__ == "__main__":
    run()
