"""Check TESS pipeline threshold crossings in every listed overlapping search."""

from tpf1438 import names
from pathlib import Path
import csv, requests, re, time
from measure import write

base = "https://archive.stsci.edu"
url = base + "/tess/bulk_downloads/bulk_downloads_tce.html"
sectors = {int(f.split("-")[1][1:]) for f in names()}


def run():
    entries = re.findall(
        'href="([^"]+tcestats.csv)"', requests.get(url, timeout=60).text
    )
    obs = []
    summary = []
    for path in entries:
        f = Path(path.split("/")[-1])
        a, b = map(int, re.search(r"-s(\d+)-s(\d+)_", f.name).groups())
        if not any(a <= s <= b for s in sectors):
            continue
        if not f.exists():
            time.sleep(3)
            try:
                r = requests.get(base + path, timeout=150)
                r.raise_for_status()
                assert b"ticid" in r.content[:20000]
                f.write_bytes(r.content)
            except Exception as e:
                print(f, e, flush=True)
                summary.append(dict(file=f.name, hits="error"))
                continue
        hits = 0
        with f.open() as h:
            for row in csv.DictReader(line for line in h if not line.startswith("#")):
                if int(row["ticid"]) != 229650439:
                    continue
                hits += 1
                obs.append(
                    dict(
                        file=f.name,
                        **{
                            k: row[k]
                            for k in [
                                "ticid",
                                "tce_period",
                                "tce_time0bt",
                                "tce_depth",
                                "tce_duration",
                            ]
                        },
                    )
                )
                print(f, row["tce_period"], row["tce_depth"], flush=True)
        summary.append(dict(file=f.name, hits=hits))
        if obs:
            write("cross1438.csv", obs)
        write("audit1438.csv", summary)


if __name__ == "__main__":
    run()
