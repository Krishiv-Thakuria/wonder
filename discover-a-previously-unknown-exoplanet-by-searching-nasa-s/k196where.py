"""Estimate the location and depth of missing light in native Kepler-196 pixels."""

from pathlib import Path
import csv
import numpy as np


def rows():
    p = Path("k196pixels.csv")
    if not p.is_file():
        p = Path(__file__).with_name(p.name)
    return list(csv.DictReader(p.open()))


def merge(a):
    y = np.array(
        [
            [float(v[k]) for k in ["sap", "core", "all", "outside", "east", "north"]]
            for v in a
        ]
    )
    wt = np.array([float(v["error"]) ** (-2) for v in a])
    return wt @ y / wt.sum()


def run():
    a = rows()
    for key in ["b", "c", "d", "trial"]:
        v = [r for r in a if r["name"] == key and r["shift"] == "0"]
        if not v:
            continue
        m = merge(v)
        print(
            key,
            len(v),
            "depths and moments",
            np.round(m, 2),
            "position",
            np.round(m[-2:] / m[2], 2),
        )
        if key != "trial":
            continue
        for subset in ["train", "check", "odd", "even"]:
            b = [
                r
                for r in v
                if r["sample"] == subset
                or (
                    subset in ["odd", "even"]
                    and int(r["cycle"]) % 2 == int(subset == "odd")
                )
            ]
            print(subset, len(b), np.round(merge(b)[:4], 1))
        ctrl = np.array(
            [merge([r for r in a if int(r["shift"]) == i]) for i in range(1, 83)]
        )
        print("spread", np.round(np.std(ctrl, axis=0, ddof=1), 2))
        print("higher counts", np.sum(ctrl >= m, axis=0))
        print(
            "position noise scale",
            np.round(np.std(ctrl[:, -2:], axis=0, ddof=1) / abs(m[2]), 2),
        )
        near = np.array(
            [merge([r for r in v if r["q"] != q]) for q in set(r["q"] for r in v)]
        )
        print(
            "Omit quarters", np.round(near.min(0)[:4], 1), np.round(near.max(0)[:4], 1)
        )


if __name__ == "__main__":
    run()
