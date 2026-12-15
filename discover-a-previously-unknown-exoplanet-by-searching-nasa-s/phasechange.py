"""Measure the old training forecasts with each stage of the revised binary search."""

from cbphase import read, write, build, raw, np, Path
from cbscan import choose
from cbtest import events
import sys

fields = ["10020423", "6762829", "4245897", "5597970", "2860594"]


def check():
    before = []
    after = []
    stats = []
    stars = read("cbcontrols.csv") + read("cbstars.csv")
    for k in fields:
        v = next(r for r in stars if r["kic"] == k)
        s = raw(v, "train")
        for tag, folder in [("first", "cbscans"), ("second", "phases")]:
            rows = read(Path(folder) / (k + ".csv"))
            if tag == "first":
                before += rows
            else:
                after += rows
            z = choose(rows)
            r = max((r for r in z if r["sign"] == "1"), key=lambda r: float(r["score"]))
            for sub in (False, True):
                x = build(v, s, float(r["speed"]), [float(r["width"])], subtract=sub)[0]
                _, _, q, a = events(x, r)
                n = len(q)
                score = min(a.sum(0)) / np.sqrt(max(1, n))
                if tag == "second" and sub:
                    assert n == int(r["n"]) and abs(score - float(r["score"])) < 1e-7
                stats.append(
                    dict(
                        kic=k,
                        search=tag,
                        period=r["period"],
                        speed=r["speed"],
                        old_n=r["n"],
                        old_score=r["score"],
                        subtract=int(sub),
                        n=n,
                        positive=int(sum(a.min(1) > 0)),
                        score=score,
                    )
                )
    write("phasebefore.csv", before)
    write("phaseafter.csv", after)
    write("phasechange.csv", stats)


def run():
    stats = read("phasechange.csv")
    for k in fields:
        vals = [v for v in stats if v["kic"] == k]
        for folder, tag in [("before", "first"), ("after", "second")]:
            data = [
                v
                for v in read("phase" + folder + ".csv")
                if v["kic"] == k and v["sign"] == "1"
            ]
            top = max(data, key=lambda r: float(r["score"]))
            assert all(
                v["period"] == top["period"] and v["old_score"] == top["score"]
                for v in vals
                if v["search"] == tag
            )
        print(
            k,
            round(float(vals[0]["old_score"]), 2),
            *[f"{float(r['score']):.2f}({r['n']})" for r in vals],
            round(float(vals[3]["period"]), 5),
        )


if __name__ == "__main__":
    if "--measure" in sys.argv:
        check()
    run()
