"""Assess whether TESS training peaks select eclipses in a published K2 binary catalog."""

from pathlib import Path
from collections import defaultdict
import csv, requests, sys, gzip, math
from checkback import read, key
from beatlist import write

url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/244/11/table9&-out.all=1&-out.max=8000"


def fetch():
    q = requests.get(url, timeout=100)
    q.raise_for_status()
    Path("kruse.tsv").write_bytes(q.content)


def select():
    hosts = {r["epic"] for r in read("backhosts.csv")}
    with open("kruse.tsv") as f:
        data = list(
            csv.DictReader(
                (l for l in f if l.strip() and not l.startswith("#")), delimiter="\t"
            )
        )[2:]
    assert len(data) == 1060
    out = []
    for v in data:
        k = v["EPIC"].strip()
        if k not in hosts:
            continue
        out.append(
            dict(
                epic=k,
                entry=v["recno"].strip(),
                campaign=v["C"].strip(),
                binary=v["m_EPIC"].strip(),
                p=float(v["Per"]),
                e=float(v["t0"]) - 2000,
                dur_h=float(v["Dur"]),
                depth=float(v["Depth"]),
                dp=max(float(v["E_Per"]), float(v["e_Per"])),
                dt=max(float(v["E_t0"]), float(v["e_t0"])),
            )
        )
    print("catalog", len(data), "entries", len(out), "matches")
    write("backbinary.csv", out)


def training():
    from backrun import run_one

    for k in read("backhosts.csv"):
        if k["epic"] in {r["epic"] for r in read("backbinary.csv")}:
            run_one(k, Path("backscan"))


def observe():
    by = defaultdict(list)
    for r in read("backbinary.csv"):
        by[r["epic"]].append(r)
    fitted = {r["epic"]: float(r["period"]) for r in read("binaryfits.csv")}
    if "--partial" in sys.argv:
        files = [Path("backscan") / k for k in sorted(by)]
        preds = [v for f in files for v in read(f / "pred.csv")]
        events = [v for f in files for v in read(f / "ev.csv")]
    else:
        preds = read("backpred.csv")
        with gzip.open("backwindows.csv.gz", "rt") as f:
            events = list(csv.DictReader(f))
    group = defaultdict(list)
    for v in events:
        if v["epic"] in by:
            group[key(v)].append(v)
    out = []
    for v in preds:
        k = v["epic"]
        if k not in by:
            continue
        hits = relaxed = same = 0
        predicted = 0
        matched_sum = 0
        selected_sectors = set()
        common = float(max(by[k], key=lambda u: float(u["depth"]))["p"])
        shared_score = 0
        overlap = total = 0
        secs = set()
        for r in group[key(v)]:
            t = float(r["center"])
            score = float(r["combined_z"])
            total += score
            exact = wider = coupled = False
            matches = False
            for u in by[k]:
                p = float(u["p"])
                e = float(u["e"])
                n = round((t - e) / p)
                delta = abs(t - e - n * p)
                width = 0.5 * (float(v["width"]) + float(u["dur_h"]) / 24)
                err = math.hypot(float(u["dt"]), n * float(u["dp"]))
                exact |= delta <= width
                matches |= abs(t - e - round((t - e) / fitted[k]) * fitted[k]) <= width
                coupled |= abs(t - e - round((t - e) / common) * common) <= width
                wider |= delta <= width + err
            if matches:
                predicted += 1
                matched_sum += score
                selected_sectors.add(r["sector"])
            if coupled:
                same += 1
                shared_score += score
            if exact:
                hits += 1
                overlap += score
                secs.add(r["sector"])
            relaxed += int(wider)
        n = int(v["cycles"])
        out.append(
            dict(
                epic=k,
                sign=v["sign"],
                rank=v["rank"],
                period=v["period"],
                score=v["score"],
                n=n,
                hits=hits,
                sectors=len(secs),
                expanded_hits=relaxed,
                shared_hits=same,
                fitted_hits=predicted,
                fitted_frac=matched_sum / total,
                fitted_sectors=len(selected_sectors),
                shared_frac=shared_score / total,
                frac=overlap / total,
                rest=(total - overlap) / math.sqrt(n - hits) if n > hits else "",
            )
        )
    write("backbinaryhits.csv", out)
    for v in out:
        if int(v["rank"]) == 1 and v["sign"] == "1":
            print(
                v["epic"],
                round(float(v["period"]), 5),
                v["n"],
                v["hits"],
                v["expanded_hits"],
                v["shared_hits"],
                round(v["frac"], 3),
            )
    for s in ("1", "-1"):
        print(
            s,
            "matched half",
            sum(
                v["sign"] == s
                and v["frac"] >= 0.5
                and v["hits"] >= 3
                and v["sectors"] >= 2
                for v in out
            ),
        )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    if "--fetch" in sys.argv or "--local" in sys.argv:
        select()
    if "--rescan" in sys.argv:
        training()
    if "--catalog" not in sys.argv:
        observe()
