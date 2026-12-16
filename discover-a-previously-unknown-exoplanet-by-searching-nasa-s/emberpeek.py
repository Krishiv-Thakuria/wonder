"""Report survival against out-of-window oscillations for a single sign per star."""

from emberoutside import read, training, measure, models, write, retrieve, np
from emberrun import selected
import sys
from pathlib import Path


def peek(band):
    cache = Path("pre_screen")
    cache.mkdir(exist_ok=True)
    out = []
    for i, r in enumerate(v for v in read("emberplan.csv") if v["band"] == band):
        table = Path("emberscan") / (r["tic"] + ".csv")
        if not table.exists():
            continue
        ok = [v for v in read(table) if selected(v) and int(v["sign"]) == 1]
        if not ok:
            continue
        v = max(ok, key=lambda q: float(q["score"]))
        dest = cache / (r["tic"] + ".csv")
        if not dest.exists():
            t, y, meta, sha = retrieve(v["file"])
            assert sha == v["sha"]
            k = training(t, [v])
            stat = measure(t, y, [v])[0]
            assert abs(stat[0] - float(v["score"])) < 1.0e-5
            row = {
                a: v[a]
                for a in (
                    "tic",
                    "file",
                    "sha",
                    "period",
                    "epoch",
                    "duration",
                    "crowd",
                    "score",
                    "n",
                    "positive",
                    "sap_loss",
                    "pdc_loss",
                )
            }
            row["median"] = np.median(y[:, 0])
            for mode, res in models(t, y, k):
                j = mode["mode"]
                x = measure(t, res, [v])[0]
                row["rot" + str(j)] = float(v["period"]) * mode["f"]
                row["seconds" + str(j)] = mode["seconds"]
                row["after" + str(j)] = x[0]
            write(dest, [row])
            print(
                i,
                r["tic"],
                round(float(v["period"]), 6),
                round(row["rot1"], 4),
                *[round(float(row[f]), 2) for f in ["score", "after1", "after6"]],
                flush=True,
            )
        out.extend(read(dest))
    if out:
        write("emberpeek_" + band + ".csv", out)
    print(len(out), "positive leaders")


if __name__ == "__main__":
    peek(sys.argv[1])
