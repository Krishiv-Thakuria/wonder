"""Known periods and pipeline detections on the extension fields. Rerun after archive1438.py and catalogs.py."""

from extended import eligible, Path
from measure import write
import csv


def run():
    keys = {r.split()[0] for r in eligible}
    result = []
    for f in ["toi", "ctoi", "ps"]:
        for r in csv.DictReader(open(f + ".csv")):
            k = r.get("TIC ID", r.get("tic_id", "")).replace("TIC ", "")
            if k not in keys:
                continue
            label = r.get(f.upper(), r.get("pl_name", ""))
            p = r.get("Period (days)", r.get("pl_orbper", ""))
            result.append(dict(tic=k, source=f, name=label, period=p))
    for f in sorted(Path(".").glob("*_dvr-tcestats.csv")):
        with f.open() as h:
            lines = (v for v in h if not v.startswith("#"))
            header = next(lines).strip().split(",")
            idx = header.index("ticid")
            j = header.index("tce_period")
            for line in lines:
                vals = line.split(",", j + 1)
                if vals[idx] in keys:
                    result.append(
                        dict(tic=vals[idx], source="tce", name=f.name, period=vals[j])
                    )
    write("notices54.csv", result)


if __name__ == "__main__":
    run()
