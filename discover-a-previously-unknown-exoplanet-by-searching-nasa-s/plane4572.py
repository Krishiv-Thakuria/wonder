"""Check the passing clock against Tschudi's independent report of TOI-4572.03."""

import csv
import gzip

import numpy as np

from beatlist import read, write


def run():
    rows = read("planetest.csv")
    passed = [r for r in rows if int(r["passed"])]
    assert (
        len(passed) == 1
        and passed[0]["tic"] == "154940895"
        and passed[0]["rank"] == "2"
    )
    period, epoch = 4.899196, 2461.3439
    table = []
    summary = []
    for part in ("train", "test"):
        with gzip.open(f"plane{part}events.csv.gz", "rt") as f:
            data = [
                v
                for v in csv.DictReader(f)
                if v["tic"] == passed[0]["tic"]
                and v["sign"] == "1"
                and v["rank"] == "2"
            ]
        t = np.array([float(v["time"]) for v in data])
        n = np.rint(
            (t - float(passed[0]["epoch"])) / float(passed[0]["period"])
        ).astype(int)
        dt = (t - epoch) - period * np.rint((t - epoch) / period)
        gap = np.abs(dt) * 24
        assert np.array_equal(gap < 1, n % 2 == 1)
        assert max(gap[gap < 1]) < 0.2 and min(gap[gap >= 1]) > 58
        for i, r in enumerate(data):
            table.append(
                dict(
                    part=part,
                    cycle=n[i],
                    published=int(gap[i] < 1),
                    minutes_to_published=gap[i] * 60,
                    **r,
                )
            )
        for on in (True, False):
            sel = (gap < 1) == on
            for kind in ("pdc", "sap", "pdc_line", "sap_line"):
                z = np.array([float(r[kind]) for r in data])[sel]
                dep = np.array([float(r["depth_" + kind]) for r in data])[sel]
                a = dict(
                    part=part,
                    published=int(on),
                    channel=kind,
                    n=len(z),
                    positive=sum(z > 0),
                    score=sum(z) / np.sqrt(len(z)),
                    ppm=dep.mean(),
                    sem=dep.std(ddof=1) / np.sqrt(len(z)),
                    max_offset_min=max(gap[sel]) * 60,
                )
                summary.append(a)
                if kind == "pdc":
                    print(
                        part,
                        on,
                        len(z),
                        sum(z > 0),
                        round(a["score"], 2),
                        round(a["ppm"]),
                        round(a["sem"]),
                    )
    write("plane4572.csv", table)
    write("plane4572summary.csv", summary)


if __name__ == "__main__":
    run()
