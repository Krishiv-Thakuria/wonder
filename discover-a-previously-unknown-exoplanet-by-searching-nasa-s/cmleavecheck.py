"""Sum the photometric gains by omitted visit or season."""

from pathlib import Path
from math import isclose
import csv, sys


def read(name):
    p = Path(name)
    if not p.exists():
        p = Path(__file__).with_name(name)
    with p.open() as f:
        return list(csv.DictReader(f))


def run(group="full"):
    stem = "cmleave" if group == "full" else "cmquiet"
    summary = []
    for suffix in ["sap6", "pdc6", "sap0", "pdc0"]:
        rows = [
            v
            for v in read(stem + "_" + suffix + ".csv")
            if v.get("group", "full") == group
        ]
        parts = [
            v
            for v in read(stem + "parts_" + suffix + ".csv")
            if v.get("group", "full") == group
        ]
        scores = {}
        for row in rows:
            tag = row["omit"]
            got = [v for v in parts if v["omit"] == tag]
            if tag != "none":
                assert {v["sector"] for v in got} == set(tag.split("-"))
            assert len(got) == len({(v["sector"], v["block"]) for v in got})
            s = sum(float(v["gain"]) for v in got)
            assert isclose(s, float(row["test"]), abs_tol=1e-6)
            scores[tag] = s
        alone = [s for k, s in scores.items() if k.isdigit()]
        assert len(alone) == 17
        summary.append(
            dict(
                group=group,
                series=suffix,
                single=sum(s > 0 for s in alone),
                g26=scores["26"],
                g56=scores["56"],
                early=scores["16-24-25-26"],
                late=scores["76-78-79-82-83-84-85-86"],
                middle=scores.get("52-56-57-58-59", ""),
            )
        )
        print(
            group,
            suffix,
            *[
                round(x, 1) if isinstance(x, float) else x
                for x in list(summary[-1].values())[2:]
            ],
        )
    return summary


if __name__ == "__main__":
    for g in sys.argv[1:] or ["full"]:
        run(g)
