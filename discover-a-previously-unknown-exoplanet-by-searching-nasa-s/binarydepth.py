"""Fixed TESS contrasts at published binary clocks, without folding on the TESS fit."""

from backbinary import read, write, defaultdict
from compact109 import cache, collect, load, sector
import numpy as np, sys


def predicted(epic, signal, kind, p, e, d, sectors):
    rows = []
    for s, (t, y) in sectors.items():
        if len(t) < 800:
            continue
        for i in np.unique(np.rint((t - e) / p)).astype(int):
            mid = e + i * p
            start, end = np.searchsorted(t, [mid - 1.65 * d, mid + 1.65 * d])
            x = (t[start:end] - mid) / d
            flux = y[start:end]
            w = (abs(x) > 0.77) & (abs(x) < 1.65)
            h = abs(x) < 0.42
            need = max(8, int(0.45 * 720 * d))
            if min(h.sum(), (w & (x < 0)).sum(), (w & (x > 0)).sum()) < need:
                continue
            a, b = np.polyfit(x[w], flux[w], 1)
            z = flux - (x[:, None] * a + b)
            c, r = -np.mean(z[h], axis=0)
            rows.append(
                dict(
                    epic=epic,
                    entry=signal,
                    kind=kind,
                    p=p,
                    e=e,
                    sector=s,
                    cycle=i,
                    center=mid,
                    duration=d,
                    corrected=c,
                    raw=r,
                )
            )
    return rows


def run():
    hosts = {v["epic"]: v for v in read("backhosts.csv")}
    info = defaultdict(list)
    for r in read("backbinary.csv"):
        info[r["epic"]].append(r)
    results = []
    for k, signals in info.items():
        common = float(max(signals, key=lambda v: float(v["depth"]))["p"])
        obs = {}
        for f in hosts[k]["tess"].split():
            if "--fetch" in sys.argv:
                cache.mkdir(exist_ok=True)
                collect(f)
            obs[sector(f)] = load(f)
        for v in signals:
            p, e, d = float(v["p"]), float(v["e"]), float(v["dur_h"]) / 24
            results += predicted(k, v["entry"], "listed", p, e, d, obs)
            if p != common:
                results += predicted(k, v["entry"], "shared", common, e, d, obs)
    write("binarydepth.csv", results)


def summarize():
    info = {(r["epic"], r["entry"]): r for r in read("backbinary.csv")}
    groups = defaultdict(list)
    for v in read("binarydepth.csv"):
        groups[v["epic"], v["entry"], v["kind"]].append(v)
    for (k, n, kind), rows in groups.items():
        z = np.array([[float(v["corrected"]), float(v["raw"])] for v in rows])
        pos = sum(z.min(1) > 0)
        print(
            k,
            n,
            kind,
            len(rows),
            pos,
            *np.rint(z.mean(0)).astype(int),
            "se",
            *np.rint(z.std(0, ddof=1) / np.sqrt(len(rows))).astype(int),
            "med",
            *np.rint(np.median(z, axis=0)).astype(int),
        )
        v = info[k, n]
        for r in rows:
            t = float(r["center"])
            assert abs(t - float(v["e"]) - int(r["cycle"]) * float(r["p"])) < 1e-8


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        run()
    summarize()
