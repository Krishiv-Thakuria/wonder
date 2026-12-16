"""Process the newest fast light curve in each group. Never open the earlier holdout."""

import sys
import time

from emberbridge import Path, read, retrieve, write
from emberscan import refine


def fit(r, save=True):
    fname = r["search"]
    t, y, meta, sha = retrieve(fname, save=save)
    out = refine(t, y)
    prediction = []
    for a in out:
        prediction.append(
            dict(
                tic=r["tic"],
                file=fname,
                sha=sha,
                points=len(t),
                lo=min(t),
                hi=max(t),
                crowd=meta[0],
                frac=meta[1],
                **a,
            )
        )
    return prediction


def selected(a):
    return (
        float(a["score"]) >= 7.6
        and min(float(a["raw"]), float(a["corr"])) >= 6
        and float(a["drop"]) >= 5.8
        and int(a["n"]) >= 4
        and int(a["positive"]) > 0.60 * int(a["n"])
    )


def run(band):
    group = [v for v in read("emberplan.csv") if v["band"] == band]
    out = Path("emberscan")
    out.mkdir(exist_ok=True)
    misses = []
    successes = []
    failed = 0
    for j, v in enumerate(group):
        f = out / (v["tic"] + ".csv")
        if not f.exists():
            start = time.monotonic()
            try:
                rows = fit(v, save="--stream" not in sys.argv)
                assert rows and len(rows) <= 16
            except (KeyboardInterrupt, SystemExit):
                raise
            except Exception as ex:
                misses.append([v["tic"], v["search"]])
                print("retry", j, v["tic"], str(ex)[:140], flush=True)
                failed += 1
                if failed >= 4:
                    raise
                time.sleep(20)
                continue
            failed = 0
            write(f, rows)
            best = rows[0]
            print(
                j,
                v["tic"],
                round(best["period"], 7),
                round(best["score"], 2),
                round(max(r["score"] for r in rows if r["sign"] == -1), 2),
                sum(selected(r) for r in rows),
                round(time.monotonic() - start, 2),
                flush=True,
            )
        successes += read(f)
    if misses:
        print("Pending", len(misses), flush=True)
    else:
        write("ember_" + band + ".csv", successes)
        print(
            "complete",
            len(group),
            len(successes),
            "forecasts",
            sum(selected(r) for r in successes),
            flush=True,
        )


if __name__ == "__main__":
    run(sys.argv[1])
