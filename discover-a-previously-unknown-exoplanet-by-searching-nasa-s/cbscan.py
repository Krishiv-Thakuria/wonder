"""Look for transits of a moving star without specifying a planet period.
The interpolation variable is the ratio of the two projected speeds, at conjunction.
"""

import sys
from pathlib import Path
from time import perf_counter
from cbcontrol import prepare, profile, read, write, np, one, widths

speeds = (0.0, 0.2875, 0.3875, 0.4625, 0.55, 0.65, 0.75, 0.85)


def scan(v):
    started = perf_counter()
    kic = v["kic"]
    b = float(v["p"])
    lo, hi = 4 * b, min(10 * b, 145.0)
    series = prepare(v, "train")
    result = []
    if hi <= lo or len(series) < 3:
        return []
    for speed in speeds:
        shift = b * speed / (2 * np.pi)
        table = profile(series, shift)
        for j, d in enumerate(widths):
            for r in one(table[j], lo, hi, d, 6):
                result.append(
                    dict(kic=kic, binary=b, speed=speed, shift=shift, width=d, **r)
                )
    if not result:
        return []
    best = max((v for v in result if v["sign"] == 1), key=lambda v: v["score"])
    print(
        kic,
        len(series),
        len(result),
        round(perf_counter() - started, 2),
        *(
            round(best[x], 5)
            for x in ("period", "epoch", "speed", "width", "score", "positive", "n")
        ),
        flush=True,
    )
    return result


def choose(rows):
    out = []
    for sign in (1, -1):
        for moving in [True, False]:
            ordered = sorted(
                [
                    v
                    for v in rows
                    if int(v["sign"]) == sign and bool(float(v["speed"])) == moving
                ],
                key=lambda v: -float(v["score"]),
            )
            periods = []
            for x in ordered:
                p = float(x["period"])
                if any(abs(p / t - 1) < 0.008 for t in periods):
                    continue
                periods.append(p)
                out.append(dict(**x, rank=len(periods) if moving else 0))
                if not moving or len(periods) == 4:
                    break
    return out


def select(fields, grid):
    best = []
    for v in fields:
        best.extend(choose([r for r in grid if r["kic"] == v["kic"]]))
    return best


def run():
    control = "--controls" in sys.argv
    tag = "control" if control else ""
    fields = read("cbcontrols.csv" if control else "cbstars.csv")
    folder = Path("cbscans")
    folder.mkdir(exist_ok=True)
    grid = []
    if "--select" in sys.argv:
        grid = read("cb" + tag + "grid.csv")
    else:
        for v in fields:
            k = v["kic"]
            f = folder / (k + ".csv")
            if f.exists():
                grid += read(f)
                continue
            if float(v["p"]) * 4 >= 145:
                continue
            if "--ready" in sys.argv:
                # Process only a completed field, once the download advances to a later target.
                done = [
                    l.split()[1]
                    for l in Path("cbtrain.log").read_text().splitlines()
                    if len(l.split()) == 4 and l.split()[0].isdigit()
                ]
                if k not in done or k == done[-1]:
                    break
            rows = scan(v)
            if rows:
                tmp = f.with_suffix(".part")
                write(tmp, rows)
                tmp.replace(f)
                grid += read(f)
        write("cb" + tag + "grid.csv", grid)
    best = select(fields, grid)
    write("cb" + tag + "pred.csv", best)
    print("forecasts", len(best), len(set(r["kic"] for r in best)))


if __name__ == "__main__":
    run()
