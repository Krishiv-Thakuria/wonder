"""Separate period proximity from actual overlap with catalog transits."""

from collections import defaultdict
from raysearch import np, source, series, write, parts, summarize, sys, Path
from sunrise import exposure, base


def sources():
    cat = defaultdict(list)
    for r in source("raykois.csv"):
        cat[r["kepid"]].append(
            (
                r["kepoi_name"],
                float(r["koi_period"]),
                float(r["koi_time0bk"]),
                float(r["koi_duration"]) / 24,
            )
        )
    for r in source("raytces.csv"):
        cat[r["kic"]].append(
            (
                r["table"] + "_" + r["n"],
                float(r["period"]),
                float(r["epoch"]),
                float(r["hours"]) / 24,
            )
        )
    for r in source("rayplanets.csv"):
        e = float(r["pl_tranmid"]) - 2454833.0 if r["pl_tranmid"] else None
        d = float(r["pl_trandur"]) / 24 if r["pl_trandur"] else None
        cat[r["kepid"]].append((r["pl_name"], float(r["pl_orbper"]), e, d))
    return cat


def extra():
    out = []
    masks = source("dawnmasks.csv")
    for r in source("rayplanets.csv"):
        p = float(r["pl_orbper"])
        m = [v for v in masks if v["kic"] == r["kepid"]]
        gap = min(abs(p / float(v["p"]) - 1) for v in m)
        if gap > 0.002:
            out.append(dict(**r, fraction=gap))
    write("rayextra.csv", out)
    print("additional periods", len(out))


def times(p, e):
    return e + np.arange(np.ceil((130 - e) / p), np.floor((1591 - e) / p) + 1) * p


def near(t, p, e, width):
    return abs((t - e + p / 2) % p - p / 2) < width


def compare(group):
    cat = sources()
    out = []
    for mode in ["dawn", "ray", "curve"]:
        for r in source(f"{mode}{group:02}_pred.csv"):
            k = r["kic"]
            p, e, d = [float(r[j]) for j in ["p", "e", "width"]]
            t = times(p, e)
            rows = []
            for label, q, f, h in cat[k]:
                m = n = 0
                if f is not None and h:
                    w = (d + h + exposure) / 2
                    n = near(t, q, f, w).sum() / max(1, len(t))
                    v = times(q, f)
                    m = near(v, p, e, w).sum() / max(1, len(v))
                rows.append([label, q, abs(p / q - 1), n, m, min(n, m)])
            cover = max(rows, key=lambda a: a[5])
            close = min(rows, key=lambda a: a[2])
            out.append(
                dict(
                    mode=mode,
                    kic=k,
                    rank=r["rank"],
                    sign=r["sign"],
                    p=p,
                    e=e,
                    width=d,
                    period_neighbor=close[0],
                    period_other=close[1],
                    period_difference=close[2],
                    best_overlap=cover[0] if cover[5] else "",
                    overlap_period=cover[1] if cover[5] else "",
                    prediction_fraction=cover[3],
                    other_fraction=cover[4],
                    smaller_fraction=cover[5],
                )
            )
    write(f"ray{group:02}_cross.csv", out)
    print(
        group,
        len(out),
        sum(r["period_difference"] < 0.001 for r in out),
        sum(r["smaller_fraction"] > 0.35 for r in out),
    )


def demo():
    k = "4633570"
    m = [v for v in source("dawnmasks.csv") if v["kic"] == k]
    a = [v for v in source("dawn01_train.csv") if v["kic"] == k]
    path = Path("dawn01_search") / (k + ".csv")
    r = next(
        v
        for v in (source(path) if path.exists() else source("dawn01_pred.csv"))
        if v["kic"] == k and int(v["sign"]) == 1 and int(v["rank"]) == 1
    )
    _, q, f, h = next(v for v in sources()[k] if v[0] == "Kepler-158 d")
    known = dict(p=q, t=f, dur=h * 24)
    p, e, d = [float(r[j]) for j in ["p", "e", "width"]]
    t = times(p, e)
    overlap = near(t, q, f, (d + h + exposure) / 2)
    cases = []
    for case, new, excluded in [
        ("original", r, []),
        ("known", dict(p=q, e=f, width=h), []),
        ("remasked", r, [known]),
    ]:
        data = series(a, m + excluded)
        values = summarize(parts(data, new)[0])
        cases.append(
            dict(
                case=case,
                p=new["p"],
                ratio=p / q,
                times=len(t),
                overlaps=sum(overlap),
                **values,
            )
        )
    write("ray158.csv", cases)


if __name__ == "__main__":
    if sys.argv[1] == "extra":
        extra()
    elif sys.argv[1] == "example":
        demo()
    else:
        compare(int(sys.argv[1]))
