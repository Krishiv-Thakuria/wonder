"""Look for trial dip windows coinciding with published alternatives for the same object."""

from collections import defaultdict, Counter
from twosky import archive, read, write, base, Path
import sys, math, csv, gzip


def references():
    fields = {v["epic"] for v in read(base / "twohosts.csv")}
    out = {}
    for r in archive():
        item = r["epic_hostname"].replace("EPIC ", "")
        if item not in fields:
            continue
        period, epoch, d = [
            float(r[k] or 0.0) for k in ["pl_orbper", "pl_tranmid", "pl_trandur"]
        ]
        if not (period > 0 and 2400000 < epoch < 2500000 and 0 <= d < period * 8):
            continue
        v = dict(
            epic=item,
            entry=r["pl_name"],
            default=r["default_flag"],
            disposition=r["disposition"],
            period=period,
            epoch=epoch - 2457000,
            hours=d or 2.5,
            imputed=int(d == 0),
        )
        out[tuple(v.values())] = v
    data = [out[k] for k in sorted(out)]
    write("k2clocks.csv", data)
    return data


def residual(time, ref):
    p, e = [float(ref[k]) for k in ("period", "epoch")]
    return ((time - e + 0.5 * p) % p - 0.5 * p) * 24


def hit(v, ref, w):
    return abs(residual(float(v["center"]), ref)) <= 0.5 * (
        float(ref["hours"]) + w * 24
    )


def contrast(k, record, ev, clocks):
    sign = int(record["sign"])
    w = float(record["width"])
    power = [
        max(0.0, sign * (float(v["corrected_z"]) + float(v["pointing_z"])) / 2)
        for v in ev
    ]
    ranked = []
    for ref in clocks:
        ids = [i for i, v in enumerate(ev) if hit(v, ref, w)]
        if len(ids) < 3:
            continue
        share = sum(power[i] for i in ids) / max(1.0e-8, sum(power))
        if share < 0.5:
            continue
        left = [
            sign * (float(v["corrected_z"]) + float(v["pointing_z"])) / 2
            for i, v in enumerate(ev)
            if i not in ids
        ]
        ranked.append(
            dict(
                epic=k,
                sign=sign,
                rank=record["rank"],
                prediction=record["period"],
                score=record["k2_score"],
                windows=len(ev),
                hits=len(ids),
                share=round(share, 6),
                score_remaining=round(sum(left) / math.sqrt(max(1, len(left))), 5),
                entry=ref["entry"],
                period=ref["period"],
                epoch=ref["epoch"],
                default=ref["default"],
                hours=ref["hours"],
            )
        )
    if ranked:
        return max(ranked, key=lambda r: (r["share"], r["hits"], int(r["default"])))


def example(refs):
    from k2search import analyze

    k = "211808055"
    row = next(v for v in read(base / "twohosts.csv") if v["epic"] == k)
    pred, events, _ = analyze(row)
    v = pred[0]
    ev = [t for t in events if t["sign"] == 1 and t["rank"] == 1]
    clocks = [r for r in refs if r["epic"] == k]
    a, b = [next(r for r in clocks if int(r["default"]) == d) for d in (1, 0)]
    print(contrast(k, v, ev, clocks))
    records = []
    for t in ev:
        records.append(
            dict(
                **t,
                predicted_period=v["period"],
                default_distance_h=residual(t["center"], a),
                alternate_distance_h=residual(t["center"], b),
            )
        )
    assert len(records) == 10
    write("epic211808055.csv", records)


def all_matches(refs, folder):
    bystar = defaultdict(list)
    for c in refs:
        bystar[c["epic"]].append(c)
    data = defaultdict(list)
    with gzip.open(folder / "k2clock.csv.gz", "rt") as src:
        for v in csv.DictReader(src):
            data[v["epic"], v["sign"], v["rank"]].append(v)
    flags = []
    for r in read(folder / "k2predictions.csv"):
        k, s, j = [r[col] for col in ["epic", "sign", "rank"]]
        ev = data[k, s, j]
        assert len(ev) == int(r["cycles"])
        candidate = contrast(k, r, ev, bystar[k])
        if candidate:
            flags.append(candidate)
    if flags:
        write(
            "epicmeasured.csv" if "--measured" in sys.argv else "epicmatches.csv", flags
        )
    print(
        "matches",
        len(flags),
        Counter((r["sign"], r["default"]) for r in flags),
        "fields",
        len(set(r["epic"] for r in flags)),
    )
    print(
        "rank one",
        [
            (r["epic"], r["sign"], r["hits"], r["windows"])
            for r in flags
            if int(r["rank"]) == 1
        ],
    )


if __name__ == "__main__":
    refs = references() if "--archive" in sys.argv else read(base / "k2clocks.csv")
    if "--measured" in sys.argv:
        refs = [r for r in refs if int(r["imputed"]) == 0]
    if "--example" in sys.argv:
        example(refs)
    else:
        all_matches(refs, Path() if "--local" in sys.argv else base)
