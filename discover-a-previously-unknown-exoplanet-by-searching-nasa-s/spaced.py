"""Form long-period pairs or triples before testing any older data."""

from singles import *
from itertools import combinations


def groups(paths):
    out = []
    for f in paths:
        data = list(csv.DictReader((Path("isolated") / (f + ".csv")).open()))
        out += [{k: float(v) for k, v in r.items()} for r in data]
    return out


def search(events, sign):
    ev = [r for r in events if r["sign"] == sign and r["raw"] >= 1.5]
    ev.sort(key=lambda r: r["t"])
    out = []
    for a, b in combinations(ev, 2):
        p = b["t"] - a["t"]
        if p < 32 or p > 160:
            continue
        if min(a["d"], b["d"]) / max(a["d"], b["d"]) < 0.48:
            continue
        if min(a["depth"], b["depth"]) / max(a["depth"], b["depth"]) < 0.42:
            continue
        third = [
            c
            for c in ev
            if abs(c["t"] - b["t"] - p) < max(0.06, 0.6 * a["d"])
            and min(c["depth"], a["depth"]) / max(c["depth"], a["depth"]) > 0.42
        ]
        q = [a, b] + third[:1]
        scores = np.array([min(r["score"], r["raw"] + 1.8) for r in q])
        out.append(
            dict(
                tic=int(a["tic"]),
                sign=sign,
                rank=np.sqrt(len(q))
                * np.mean(np.minimum(scores, np.min(scores) * 1.35)),
                count=len(q),
                p=p,
                epoch=a["t"],
                width=np.mean([r["d"] for r in q]),
                depth=np.mean([r["depth"] for r in q]),
                first=a["score"],
                second=b["score"],
                third=q[2]["score"] if len(q) == 3 else 0,
            )
        )
    return out


if __name__ == "__main__":
    rows = (
        Path(sys.argv[1]).read_text().splitlines()[int(sys.argv[2]) : int(sys.argv[3])]
    )
    events = []
    pairs = []
    for line in rows:
        e = groups(line.split()[-1].split(","))
        events += e
        for sign in (1, -1):
            pairs += search(e, sign)
    pairs.sort(key=lambda r: -r["rank"])
    events.sort(key=lambda r: -min(r["score"], r["raw"] + 1.8))
    for sign in [1, -1]:
        sub = [r for r in pairs if r["sign"] == sign]
        print(sign, "pairs", len(sub), "triples", sum(r["count"] == 3 for r in sub))
        for r in sub[:5]:
            print(
                r["tic"],
                np.round(
                    [
                        r[k]
                        for k in [
                            "rank",
                            "count",
                            "p",
                            "width",
                            "depth",
                            "first",
                            "second",
                            "third",
                        ]
                    ],
                    2,
                ),
            )
    write("pairs.csv", pairs)
    write("singles.csv", events[:200])
