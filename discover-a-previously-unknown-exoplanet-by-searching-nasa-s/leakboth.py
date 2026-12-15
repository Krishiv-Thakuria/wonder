"""Diagnose the surprising TESS result on EPIC 211808055 with the alternate clock."""

from tesspredict import read, base, write, cache, fold, collect, load, sector, np
import sys


def key(v):
    return str(v["sign"]), str(v["rank"])


def analyze():
    row = next(v for v in read(base / "twohosts.csv") if v["epic"] == "211808055")
    alt = next(
        v
        for v in read(base / "k2clocks.csv")
        if v["epic"] == row["epic"] and v["default"] == "0"
    )
    p, e, h = [float(alt[k]) for k in ("period", "epoch", "hours")]
    masked = dict(row, masks=row["masks"] + "|" + ",".join(map(str, (p, e, h))))
    cache.mkdir(exist_ok=True)
    summary = []
    events = []
    depths = []
    for name in row["tess"].split():
        collect(name)
        t, y = load(name)
        x = (t - e + p / 2) % p - p / 2
        side = (abs(x) > 0.18) & (abs(x) < 0.28)
        inside = abs(x) < 0.03
        assert min(sum(side), sum(inside)) > 50
        yy = (y[inside] + 1e6) / np.median(y[side] + 1e6, axis=0)
        depths.append(
            dict(
                sector=sector(name),
                n=int(inside.sum()),
                corr_pct=100 * (1 - np.median(yy[:, 0])),
                raw_pct=100 * (1 - np.median(yy[:, 1])),
            )
        )
    for source in ("k2predictions", "driftforecast"):
        pred = [r for r in read(base / (source + ".csv")) if r["epic"] == row["epic"]]
        original, ev, _ = fold(row, pred)
        revised, _, _ = fold(masked, pred)
        for a, b in zip(original, revised):
            assert key(a) == key(b)
            pairs = []
            for x in ev:
                if key(x) != key(a):
                    continue
                dt = (float(x["btjd"]) - e + p / 2) % p - p / 2
                hit = abs(dt) <= (float(a["width"]) + h / 24) / 2
                pairs.append(
                    dict(source=source, **x, delta_minutes=dt * 1440, overlaps=int(hit))
                )
            events.extend(pairs)
            summary.append(
                dict(
                    source=source,
                    sign=a["sign"],
                    rank=a["rank"],
                    period=a["period"],
                    original=a["lower"],
                    drop=a["drop"],
                    own=a["own"],
                    n=a["cycles_tess"],
                    overlap=sum(x["overlaps"] for x in pairs),
                    after=b["lower"],
                    n_after=b["cycles_tess"],
                    drop_after=b["drop"],
                )
            )
    write("leakboth.csv", summary)
    write("leakbothwindows.csv", events)
    write("leakdepth.csv", depths)
    return summary, events, depths


def report(rows, events, depths):
    assert len(rows) == 32
    print("median depths by sector")
    for q in depths:
        print(
            q["sector"], round(float(q["raw_pct"]), 1), round(float(q["corr_pct"]), 1)
        )
    for sign in ("1", "-1"):
        a = [r for r in rows if r["sign"] == sign]
        print(
            sign,
            "highest before and after",
            max(float(r["original"]) for r in a),
            max(float(r["after"]) for r in a),
        )
        for r in a:
            if float(r["original"]) > 4:
                print(
                    r["source"],
                    sign,
                    r["rank"],
                    r["period"],
                    round(float(r["original"]), 3),
                    r["n"],
                    r["overlap"],
                    round(float(r["after"]), 3),
                    r["n_after"],
                )
    cl = [e for e in events if e["source"] == "driftforecast" and key(e) == ("1", "7")]
    assert len(cl) == 5
    for e in cl:
        print(
            e["sector"],
            round(float(e["delta_minutes"]), 2),
            round(float(e["corrected_z"]), 2),
            round(float(e["raw_z"]), 2),
        )


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(
            *[
                read(base / (s + ".csv"))
                for s in ("leakboth", "leakbothwindows", "leakdepth")
            ]
        )
    else:
        report(*analyze())
