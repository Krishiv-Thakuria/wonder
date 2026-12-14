"""At broad-grid timings compare unbinned depths in both flux products with both signs."""

from broadgrid import np, inputs, Path, files, stars, write, csv, sys
from motion import measure, loadfile
import time


def one(line, names=None):
    k, masks, _, _ = inputs(line)
    path = Path("broadgrid", k + ".csv")
    dest = Path("retest", k + ".csv")
    if not path.exists() or dest.exists():
        return
    rows = [
        r
        for r in csv.DictReader(path.open())
        if int(r["rank"]) <= 4 or float(r["score"]) >= 6
    ]
    data = []
    for f in sorted(sum(files(line), []) if names is None else names):
        s, a = loadfile(f)
        for p, e, h in masks:
            a = a[abs((a[:, 0] - e + p / 2) % p - p / 2) > max(0.10, h / 24)]
        data.append((s, a))
    out = []
    for r in rows:
        sign, p, e, d = [float(r[key]) for key in ("sign", "period", "epoch", "width")]
        v = []
        for s, a in data:
            for q in measure(a, p, e, d):
                v.append([s, *q])
        if len(v) < 6:
            continue
        z = np.array(v)
        y = sign * z[:, 2:4]
        dep = y.mean(0)
        err = y.std(0, ddof=1) / np.sqrt(len(y))
        drop = (y.sum(0) - y.max(0)) / (len(y) - 1)
        eras = [
            y[m, 1].mean() if m.any() else np.nan
            for m in [z[:, 0] < 27, (z[:, 0] >= 27) & (z[:, 0] < 70), z[:, 0] >= 70]
        ]
        out.append(
            dict(
                **r,
                unbinned=len(v),
                pos=sum(y[:, 1] > 0),
                raw=dep[0],
                corrected=dep[1],
                raw_err=err[0],
                corrected_err=err[1],
                raw_drop=drop[0],
                corrected_drop=drop[1],
                z_min=min(drop / err),
                early_ppm=eras[0],
                middle_ppm=eras[1],
                late_ppm=eras[2],
            )
        )
    if out:
        write(str(dest), out)
        print(k, len(out), max(q["z_min"] for q in out), flush=True)


def combine(output="unbinned32.csv"):
    rows = [
        r
        for p in sorted(Path("retest").glob("*.csv"))
        for r in csv.DictReader(p.open())
    ]
    rows.sort(key=lambda v: -float(v["z_min"]))
    write(output, rows)
    for r in rows[:10]:
        print(
            r["tic"],
            r["sign"],
            *[
                round(float(r[k]), 4)
                for k in [
                    "period",
                    "corrected",
                    "z_min",
                    "early_ppm",
                    "middle_ppm",
                    "late_ppm",
                ]
            ],
        )


if __name__ == "__main__":
    Path("retest").mkdir(exist_ok=True)
    if "--combine" not in sys.argv:
        for _ in range(200):
            for row in stars:
                one(row)
            if len(list(Path("broadgrid").glob("*.csv"))) >= 30:
                for row in stars:
                    one(row)
                break
            time.sleep(15)
    combine()
