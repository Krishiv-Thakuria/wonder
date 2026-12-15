"""Run an independent strictly periodic search on the same control stars."""

from beatverify import compare, actual, read, write, Path, np
from beatsweep import scan_one
import sys


def run():
    stars = [v for v in read("beatstars.csv") if v["hidden"]]
    pool = Path("periodic")
    pool.mkdir(exist_ok=True)
    peaks = []
    selected = []
    for v in stars:
        k = v["kic"]
        path = Path("beatpool") / (k + ".csv")
        if not path.exists() and "--partial" in sys.argv:
            continue
        if not path.exists():
            path.parent.mkdir(exist_ok=True)
            write(path, scan_one(k))
        selected.extend(read(path)[:1])
        f = pool / (k + ".csv")
        if not f.exists():
            # Rescan all, even when the unrestricted fit picked a periodic template.
            rows = scan_one(k, offsets=(0.0,))
            write(f, rows[:1])
        peaks.extend(read(f))
        print(k, peaks[-1]["period"])
    write("beatfixed.csv", peaks)
    write("beatadaptive.csv", selected)
    fit = compare(stars, selected)
    fixed = compare(stars, peaks)
    print(
        "known times absent",
        [s["hidden"] for s in stars if not actual().get(s["hidden"])],
    )
    out = []
    for a, b in zip(fit, fixed, strict=True):
        assert a["kic"] == b["kic"] and float(a["score"]) + 1e-6 >= float(b["score"])
        out.append(
            dict(
                **a,
                fixed_period=b["period"],
                fixed_score=b["score"],
                fixed_min=b["median_min"],
                fixed_hits=b["hits"],
                fixed_match=b["timing_match"],
            )
        )
        if a["mode"]:
            print(
                a["name"],
                a["mode"],
                round(a["median_min"], 1),
                round(b["median_min"], 1),
                b["hits"],
                a["hits"],
            )
    write("beatcomparison.csv", out)


if __name__ == "__main__":
    run()
