"""Fit the same hypothetical intermediate orbit to two different triples."""

from chainlist import catalog, triplets, trusted
from beatlist import Path, read, write


def neighbors(rows):
    for i, (x, y) in enumerate(zip(rows, rows[1:])):
        for v in triplets(x["p"], y["p"], "middle"):
            options = []
            if i:
                for q in triplets(rows[i - 1]["p"], x["p"], "outer"):
                    if q["k"] == v["j"]:
                        options.append((q["pred"], "left", q["j"], rows[i - 1]))
            if i + 2 < len(rows):
                for q in triplets(y["p"], rows[i + 2]["p"], "inner"):
                    if q["j"] == v["k"]:
                        options.append((q["pred"], "right", q["k"], rows[i + 2]))
            if not options:
                continue
            opt = min(options, key=lambda item: abs(item[0] / v["pred"] - 1))
            alt, side, other, extra = opt
            yield dict(
                kic=x["kic"],
                left=x["koi"],
                right=y["koi"],
                third=extra["koi"],
                name=x["name"],
                pleft=x["p"],
                pright=y["p"],
                pthird=extra["p"],
                side=side,
                other=other,
                err=abs(alt / v["pred"] - 1),
                alt=alt,
                **v,
            )


def explore(by):
    pairs = []
    guesses = []
    for rows in by.values():
        seq = trusted(rows)
        pairs.extend(neighbors(seq))
        if len(seq) < 4:
            continue
        for i, missing in enumerate(seq[1:-1], 1):
            vals = [
                r
                for r in neighbors(seq[:i] + seq[i + 1 :])
                if r["left"] == seq[i - 1]["koi"] and r["right"] == seq[i + 1]["koi"]
            ]
            for rank, v in enumerate(sorted(vals, key=lambda v: v["err"]), 1):
                guesses.append(
                    dict(
                        missing=missing["name"] or missing["koi"],
                        hidden=missing["koi"],
                        true=missing["p"],
                        order=rank,
                        delta=v["pred"] / missing["p"] - 1,
                        **v,
                    )
                )
    pairs.sort(key=lambda v: v["err"])
    guesses.sort(key=lambda v: v["err"])
    write("chainpairs.csv", pairs)
    write("chaintestpairs.csv", guesses)
    return pairs, guesses


def select(by, pairs, guesses):
    old = {r["kic"] for r in read(Path(__file__).parent / "beatstars.csv")}
    chosen = [
        v
        for v in pairs
        if v["err"] <= 0.01 and 1.2 <= v["pred"] <= 65 and v["kic"] not in old
    ]
    stars = sorted(set(v["kic"] for v in chosen), key=int)
    cuts = [v for v in guesses if v["err"] <= 0.01]
    first = [v for v in cuts if v["order"] == 1]
    print("pairs", len(pairs), "stars", len(set(v["kic"] for v in pairs)))
    for tag, rows in [("closest", first), ("retained", cuts)]:
        print(
            tag,
            len(rows),
            len(set(v["hidden"] for v in rows)),
            [sum(abs(v["delta"]) <= a for v in rows) for a in (0.001, 0.005, 0.01)],
        )
    print(
        "all true matches",
        [
            (v["missing"], v["order"], round(v["delta"], 6))
            for v in cuts
            if abs(v["delta"]) <= 0.01
        ],
    )
    print("search", len(stars), "fields", len(chosen), "hypotheses")
    write(
        "chainstars.csv",
        [
            dict(
                kic=k,
                n=len(trusted(by[k])),
                guesses=sum(v["kic"] == k for v in chosen),
                kmag=trusted(by[k])[0]["kmag"],
                r=trusted(by[k])[0]["r"],
                rho=trusted(by[k])[0]["rho"],
            )
            for k in stars
        ],
    )
    write("chainpred.csv", chosen)
    write("chainmasks.csv", [r for k in stars for r in by[k]])
    assert len(stars) == 51 and len(chosen) == 80


if __name__ == "__main__":
    by = catalog()
    select(by, *explore(by))
