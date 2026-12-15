"""Check unshifted peaks against both earlier reports and count joint exceedances."""

from pathlib import Path
from measure import write
import csv, sys


def summarize(trials):
    folder = Path("shared" + str(trials))
    root = Path(__file__).parent
    baseline = {}
    for f in ["broadgrid.csv", "grid54.csv"]:
        for r in csv.DictReader((root / f).open()):
            if r["rank"] == "1":
                baseline[r["tic"], int(r["sign"])] = r
    assert len(baseline) == 168
    records = []
    for k in sorted({k for k, s in baseline}):
        f = folder / (k + ".csv")
        if not f.exists() and "--partial" in sys.argv:
            continue
        a = list(csv.DictReader(f.open()))
        assert len(a) == (trials + 1) * 2
        for plus, minus in zip(a[::2], a[1::2]):
            assert (
                plus["sign"] == "1"
                and minus["sign"] == "-1"
                and plus["rep"] == minus["rep"]
            )
            if plus["rep"] == "0":
                for v in [plus, minus]:
                    ref = baseline[k, int(v["sign"])]
                    for col in ["period", "epoch", "score"]:
                        assert abs(float(v[col]) - float(ref[col])) < 2.0e-6, (
                            k,
                            col,
                            v[col],
                            ref[col],
                        )
            records.append(
                dict(
                    tic=k,
                    rep=int(plus["rep"]),
                    dip=float(plus["score"]),
                    rise=float(minus["score"]),
                    gap=float(plus["score"]) - float(minus["score"]),
                    dip_period=plus["period"],
                    rise_period=minus["period"],
                    dip_epoch=plus["epoch"],
                    rise_epoch=minus["epoch"],
                )
            )
    write("rotated84.csv", records)
    # Full results and sensitivity to a gap of one point above the opposite sign.
    summary = []
    for j in range(trials + 1):
        a = [v for v in records if v["rep"] == j]
        best = {"rep": j, "n": len(a)}
        for kind in ["dip", "rise"]:
            for gap in [0, 1]:
                admitted = [
                    r
                    for r in a
                    if gap == 0 or r["gap"] * (1 if kind == "dip" else -1) >= 1
                ]
                label = kind + str(gap)
                v = max(admitted, key=lambda r: r[kind], default=None)
                best[label] = v[kind] if v else 0
                best[label + "_tic"] = v["tic"] if v else ""
                best[label + "_count"] = len(admitted)
        summary.append(best)
    write("maxima84.csv", summary)
    print("unshifted", summary[0])
    for k in ["229650439", "237204346", "317597583", "364186197"]:
        if not any(v["tic"] == k for v in records):
            continue
        base = next(r for r in records if r["tic"] == k and r["rep"] == 0)
        print(
            k,
            base["dip"],
            round(base["gap"], 3),
            [
                sum(r[label] >= base["dip"] for r in summary[1:])
                for label in ["dip0", "rise0", "dip1", "rise1"]
            ],
        )


if __name__ == "__main__":
    summarize(int(sys.argv[1]))
