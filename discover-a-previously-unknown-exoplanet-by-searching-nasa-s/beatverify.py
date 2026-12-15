"""Compare a blind template fit with archived transit times for a hidden control."""

import csv, requests, sys
from beatlist import Path, read, write
from collections import defaultdict, Counter
import numpy as np


def archive(stars):
    names = [r["hidden"][1:].lstrip("0") for r in stars if r["hidden"]]
    q = {
        "-source": "J/ApJS/225/9/table3",
        "-out.all": "1",
        "-out.max": 50000,
        "KOI": ",".join(names),
    }
    h = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=q, timeout=90
    )
    h.raise_for_status()
    Path("controltimes.tsv").write_bytes(h.content)


def actual():
    obs = defaultdict(list)
    with open("controltimes.tsv") as f:
        rows = list(
            csv.DictReader([l for l in f if l[0] != "#" and l.strip()], delimiter="\t")
        )[2:]
    for v in rows:
        if int(v["Over"]) or int(v["Out"]) or v["f_O-C"].strip():
            continue
        name = "K" + v["KOI"].strip().zfill(8)
        obs[name].append(float(v["tn"]) + 67 + float(v["O-C"]) / 1440)
    return obs


def compare(stars, peaks):
    byid = {r["kepoi_name"]: r for r in read("koi.csv")}
    phases = {v["kic"]: v for v in read("beatphases.csv")}
    obs = actual()
    entries = []
    for v in stars:
        if not v["hidden"]:
            continue
        k = v["kic"]
        target = byid[v["hidden"]]
        w = float(target["koi_duration"]) / 24
        anchor = phases[k]
        t = np.array(obs[v["hidden"]])
        if not len(t):
            continue
        for r in peaks:
            if r["kic"] != k or int(r["sign"]) != 1:
                continue
            p, e, d, m = [float(r[j]) for j in ("period", "epoch", "width", "mode")]
            u = e + np.rint((t - e) / p) * p
            fit = u - m * d * np.sin(
                (u - 800) * 2 * np.pi / float(anchor["cycle"]) + float(anchor["phase"])
            )
            error = np.abs(fit - t)
            correct = abs(p / float(v["hidden_p"]) - 1) < 0.001
            frac = np.mean(error < (w + d) / 2)
            entries.append(
                dict(
                    kic=k,
                    anchor=v["anchor"],
                    hidden=v["hidden"],
                    name=target["kepler_name"],
                    rank=r["rank"],
                    period=p,
                    reference=v["hidden_p"],
                    width=d,
                    mode=m,
                    depth=target["koi_depth"],
                    score=r["score"],
                    n=len(t),
                    hits=int(sum(error < (w + d) / 2)),
                    median_min=np.median(error) * 1440,
                    unshifted_min=np.median(abs(u - t)) * 1440,
                    period_match=int(correct),
                    timing_match=int(correct and frac >= 0.75),
                )
            )
    first = [r for r in entries if int(r["rank"]) == 1]
    print(
        "fields",
        len(first),
        "period",
        sum(v["period_match"] for v in first),
        "timing",
        sum(v["timing_match"] for v in first),
    )
    print(
        "matches",
        sum(v["hits"] for v in first),
        "/",
        sum(v["n"] for v in first),
        "median of medians (min)",
        np.median([v["median_min"] for v in first]),
    )
    print("modes", Counter(v["mode"] for v in first))
    print(
        "misses",
        [
            (v["name"], v["hidden"], v["hits"], v["n"])
            for v in first
            if not v["timing_match"]
        ],
    )
    return entries


if __name__ == "__main__":
    stars = read("beatstars.csv")
    if "--times-only" in sys.argv:
        archive(stars)
        sys.exit(0)
    if "--fetch" in sys.argv:
        archive(stars)
    if "--partial" in sys.argv:
        peaks = [
            v
            for f in Path("beatpool").glob("*.csv")
            for v in read(f)
            if int(v["rank"]) <= 3
        ]
    else:
        peaks = read("beatpred.csv")
    write("beatverify.csv", compare(stars, peaks))
