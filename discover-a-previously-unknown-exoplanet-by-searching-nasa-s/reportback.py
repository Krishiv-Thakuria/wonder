"""Cross-reference both forecasts with previously reported TESS detections."""

from collections import defaultdict, Counter
from pathlib import Path
import csv, hashlib, sys
from io import StringIO
from triggers109 import get, base, write
from identify109 import close, read


def catalogs():
    tics = {v["tic"] for v in read(base / "backhosts.csv")}
    entries = []
    for entry in read(base / "ledger109.csv"):
        f = entry["file"]
        b = get(f)
        assert hashlib.sha256(b).hexdigest() == entry["sha"], f
        h = StringIO(b.decode("utf-8-sig"))
        rows = csv.DictReader(line for line in h if not line.startswith("#"))
        for v in rows:
            if v["ticid"] not in tics:
                continue
            entries.append(
                dict(
                    file=f,
                    tic=v["ticid"],
                    id=v["tceid"],
                    period=v["tce_period"],
                    epoch=v["tce_time0bt"],
                    hours=v["tce_duration"],
                    depth=v["tce_depth"],
                    snr=v["tce_model_snr"] if "tce_model_snr" in v else "",
                )
            )
    write("backcrossings.csv", entries)
    print("pipeline reports", len(entries), "fields", len({v["tic"] for v in entries}))


def match(a, pipeline):
    candidates = defaultdict(list)
    for v in pipeline:
        candidates[v["tic"]].append(v)
    rows = []
    for v in a:
        for fit in ("", "fit_"):
            trial = dict(v, period=v[fit + "period"], epoch=v[fit + "epoch"])
            matches = [m for u in candidates[v["tic"]] if (m := close(trial, u))]
            if not matches:
                continue
            best = min(
                matches, key=lambda m: (-m["coincident_fraction"], m["relative_error"])
            )
            rows.append(
                dict(
                    epic=v["epic"],
                    tic=v["tic"],
                    sign=v["sign"],
                    rank=v["rank"],
                    timing="refined" if fit else "grid",
                    period=trial["period"],
                    epoch=trial["epoch"],
                    width=v["width"],
                    matches=len(matches),
                    **best,
                )
            )
    if rows:
        write("backaliases.csv", rows)
    print("timing matches", Counter((v["sign"], v["timing"]) for v in rows))
    for sign in ("1", "-1"):
        print(
            "all centers",
            sign,
            len(
                {
                    (v["tic"], v["rank"])
                    for v in rows
                    if v["sign"] == sign and float(v["coincident_fraction"]) == 1.0
                }
            ),
        )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        catalogs()
    else:
        match(read("backpred.csv"), read("backcrossings.csv"))
