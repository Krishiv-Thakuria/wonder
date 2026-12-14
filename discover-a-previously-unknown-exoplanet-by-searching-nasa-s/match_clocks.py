"""Look for timing or harmonic matches on other target identifiers and in the local cones."""

from measure import write
from pathlib import Path
from collections import Counter
from math import isfinite, gcd
import csv

base = Path(__file__).parent


def table(file):
    with open(file, encoding="utf-8-sig") as f:
        yield from csv.DictReader(line for line in f if not line.startswith("#"))


def lists():
    for r in table(base / "audit1438.csv"):
        path = r["file"]
        for x in table(path):
            yield (
                "TCE",
                x["ticid"],
                x["tceid"],
                x["tce_period"],
                x["tce_time0bt"],
                x["tce_duration"],
                path,
            )
    for source in ["toi", "ctoi", "ps"]:
        for r in table(source + ".csv"):
            tic = r.get("TIC ID", r.get("tic_id", "")).replace("TIC ", "")
            period = r.get("Period (days)", r.get("pl_orbper", ""))
            epoch = r.get("Transit Epoch (BJD)", r.get("Epoch (BJD)", ""))
            tag = r.get(source.upper(), r.get("pl_name", ""))
            yield (
                source,
                tic,
                tag,
                period,
                float(epoch) - 2457000 if epoch else None,
                None,
                source + ".csv",
            )


def check():
    a = next(table(base / "physical1438.csv"))
    b = next(table(base / "model6257.csv"))
    clocks = {
        "1438": (float(a["period"]), float(a["btjd400"]), float(a["hours"]) / 24),
        "6257": (float(b["period"]), float(b["btjd80"]), float(b["duration"]) / 24),
    }
    near = {
        key: {
            r["tic"]: float(r["separation"])
            for r in table(base / f"neighbors{key}.csv")
        }
        for key in clocks
    }
    ratios = [(i / j, i, j) for i in range(1, 5) for j in range(1, 5) if gcd(i, j) == 1]
    counts = Counter()
    results = []
    for source, tic, tag, period, epoch, duration, path in lists():
        try:
            p = float(period)
        except (ValueError, TypeError):
            continue
        if not isfinite(p) or p <= 0:
            continue
        counts[source] += 1
        for label, (P, E, D) in clocks.items():
            ratio, i, j = min(ratios, key=lambda u: abs(p / P / u[0] - 1))
            drift = abs(p / P / ratio - 1) * 1900
            if tic not in near[label] and drift > 2 * D:
                continue
            phase = None
            if epoch:
                t = float(epoch)
                ref = t + round((E - t) / p) * p
                step = P / j
                phase = abs((ref - E + 0.5 * step) % step - 0.5 * step)
            results.append(
                dict(
                    field=label,
                    source=source,
                    tic=tic,
                    signal=tag,
                    file=path,
                    period=p,
                    epoch=epoch,
                    hours=duration,
                    i=i,
                    j=j,
                    drift_hours=drift * 24,
                    timing_hours=phase * 24 if phase is not None else "",
                    near_arcsec=near[label].get(tic, ""),
                    period_ok=int(drift <= 2 * D),
                    compatible=int(
                        drift <= 2 * D and phase is not None and phase <= 0.5 * D
                    ),
                )
            )
    write("matched_clocks.csv", results)
    print(counts)
    for label in clocks:
        rows = [v for v in results if v["field"] == label]
        print(label, len(rows), Counter(r["source"] for r in rows if r["period_ok"]))
        print("neighbor", Counter(r["tic"] for r in rows if r["near_arcsec"] != ""))
        print(
            "matches",
            [
                (r["source"], r["tic"], r["period"], r["timing_hours"])
                for r in rows
                if r["compatible"]
            ],
        )


if __name__ == "__main__":
    check()
