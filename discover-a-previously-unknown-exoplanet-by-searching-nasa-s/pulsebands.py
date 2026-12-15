"""Separate receiver systems that contribute to the 26-day timing signal."""

import csv
import gzip

from pulsecheck import metric
from pulsemodel import model, np, project, read, wave, write

name = "J1909-3744"


def check():
    info = next(x for x in read("pulseinfo.csv") if x["name"] == name)
    p = next(x for x in read("pulsepred.csv") if x["name"] == name and x["rank"] == "1")
    with gzip.open("pulsechannel.csv.gz", "rt") as f:
        values = [v for v in csv.DictReader(f) if v["name"] == name]
    results = []
    for inst in ["all", *sorted(set(v["receiver"] for v in values))]:
        for group in ["early", "late", "both"]:
            rows = [
                v
                for v in values
                if (inst == "all" or v["receiver"] == inst)
                and (
                    group == "both"
                    or (np.floor(float(v["t"]) + 0.5) + 56000 < int(info["split"]))
                    == (group == "early")
                )
            ]
            if len(set(round(float(v["t"])) for v in rows)) < 28:
                continue
            data, unwhite = model(rows, info)
            t, w, q, y, f = data
            a, b = map(float, [p["cos"], p["sin"]])
            g = project(w * wave(t, 1 / float(p["period"]), a, b), q)
            u = g * y
            norm = g @ g
            coef = sum(u) / norm
            block = np.floor(t / 90)
            _, j = np.unique(block, return_inverse=True)
            err = np.linalg.norm(np.bincount(j, weights=g * (y - coef * g))) / norm
            fac = 1000 * np.hypot(a, b)
            results.append(
                dict(
                    instrument=inst,
                    part=group,
                    rows=len(rows),
                    days=len(set(np.floor(t + 0.5))),
                    nchan=sum(int(v["n"]) for v in rows),
                    amp_ns=coef * fac,
                    err_ns=err * fac,
                    unwhite_ns=g @ unwhite / norm * fac,
                    blocks=len(set(block)),
                    stat=metric(block, u)[1],
                )
            )
            print(inst, group, len(rows), np.round([coef * fac, err * fac], 2))
    write("pulsebands.csv", results)


if __name__ == "__main__":
    check()
