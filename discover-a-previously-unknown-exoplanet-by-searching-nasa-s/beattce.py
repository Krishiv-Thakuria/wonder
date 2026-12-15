"""Reconcile predicted Kepler companions with all four Kepler TCE deliveries."""

import math, time, requests, sys
from beatlist import read, write, Path
from collections import defaultdict, Counter

tables = ["q1_q12_tce", "q1_q16_tce", "q1_q17_dr24_tce", "q1_q17_dr25_tce"]


def fetch(hostfile="beatstars.csv", output="beattce.csv", prefix=""):
    hosts = {v["kic"] for v in read(hostfile)}
    url = "https://exoplanetarchive.ipac.caltech.edu/cgi-bin/nstedAPI/nph-nstedAPI"
    out = []
    for table in tables:
        f = Path(prefix + table + ".csv")
        if not f.exists():
            time.sleep(3)
            r = requests.get(
                url,
                params={
                    "table": table,
                    "where": "kepid in (" + ",".join(sorted(hosts)) + ")",
                    "format": "csv",
                },
                timeout=100,
            )
            r.raise_for_status()
            assert r.text.startswith("kepid"), r.text[:160]
            f.write_bytes(r.content)
        a = [
            v
            for v in read(f)
            if not ("nstedapi" in v["kepid"] and v["kepid"].strip().endswith("END"))
        ]
        print(table, len(a), len(set(x["kepid"] for x in a)), flush=True)
        for v in a:
            assert v["kepid"] in hosts
            out.append(
                dict(
                    table=table,
                    kic=v["kepid"],
                    n=v["tce_plnt_num"],
                    period=v["tce_period"],
                    epoch=v["tce_time0bk"],
                    hours=v["tce_duration"],
                    depth=v.get("tce_depth", ""),
                    snr=v.get("tce_model_snr", ""),
                    rogue=v.get("tce_rogue_flag", ""),
                )
            )
    write(output, out)


def screen(peaks):
    cats = defaultdict(list)
    for q in read("beattce.csv"):
        cats[q["kic"]].append(q)
    phases = {v["kic"]: v for v in read("beatphases.csv")}
    controls = {r["kic"] for r in read("beatstars.csv") if r["hidden"]}
    out = []
    for v in peaks:
        k = v["kic"]
        b = phases[k]
        p, e, d, m = [float(v[c]) for c in ("period", "epoch", "width", "mode")]
        centers = []
        for j in range(-1, 1 + int(1510 / p)):
            t = e + j * p
            t -= (
                m
                * d
                * math.sin(
                    (t - 800) * 2 * math.pi / float(b["cycle"]) + float(b["phase"])
                )
            )
            if 131 <= t <= 1590:
                centers.append(t)
        comp = []
        for q in cats[k]:
            P, E, D = [float(q[c]) for c in ("period", "epoch", "hours")]
            # Project the earlier fit over the whole baseline as a diagnostic.
            if not P > 0 or not D > 0:
                continue
            tol = min(0.15 * P, (d + D / 24) * 0.5)
            overlap = sum(abs((t - E + P / 2) % P - P / 2) < tol for t in centers)
            comp.append((abs(p / P - 1) < 0.001, overlap / len(centers), overlap, q))
        same, frac, n, ref = max(comp, key=lambda a: (a[0] and a[1] >= 0.5, a[1], a[0]))
        out.append(
            dict(
                kic=k,
                control=int(k in controls),
                sign=v["sign"],
                rank=v["rank"],
                period=p,
                score=v["score"],
                n=len(centers),
                overlap=n,
                fraction=frac,
                similar_period=int(same),
                table=ref["table"],
                number=ref["n"],
                tce_period=ref["period"],
                tce_epoch=ref["epoch"],
            )
        )
    for control in (0, 1):
        print(
            "control",
            control,
            Counter(
                (v["sign"], int(v["rank"]) == 1)
                for v in out
                if v["control"] == control and v["fraction"] >= 0.5
            ),
        )
    write("beatcross.csv", out)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    elif "--1546" in sys.argv:
        screen(read("peak1546.csv"))
    elif "--partial" in sys.argv:
        screen(
            [
                v
                for f in Path("beatpool").glob("*.csv")
                for v in read(f)
                if int(v["rank"]) <= 3
            ]
        )
    else:
        screen(read("beatpred.csv"))
