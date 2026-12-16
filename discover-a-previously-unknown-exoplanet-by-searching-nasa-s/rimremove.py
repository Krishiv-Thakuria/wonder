"""Explain apparent extra recoveries by removing all reported transit windows."""

from rimcontrol import candidates
from rimscan import (
    source,
    search,
    Path,
    np,
    write,
    summarize,
    parts,
    remove,
    score,
    competing,
)
from rimjudge import judge
from sunrise import clean, readcurve
from collections import defaultdict


def series(rows, mask):
    out = []
    for f in rows:
        t, y = readcurve(f)
        if not len(t):
            continue
        h = clean(t, y, mask)
        if h is None:
            continue
        u, z, sd = h
        if len(u) >= 150 and np.all(sd > 0):
            out.append((int(f["q"]), u, np.clip(z, -6 * sd, 6 * sd), sd))
    return out


def run():
    original = defaultdict(list)
    for r in source("rimdetail.csv"):
        original[r["kic"]].append(r)
    output = []
    path = Path("rimmasked")
    path.mkdir(exist_ok=True)
    for k, star, others, files in candidates():
        if k not in original:
            continue
        f = path / (k + ".csv")
        if not f.exists():
            mask = [star] + [x for x in others if x["dur"] > 0 and x["p"] > 0]
            a, b, c = [
                series([x for j, x in enumerate(files) if j % 5 in q], mask)
                for q in ((0, 2, 3), (1,), (4,))
            ]
            old = original[k]
            # Evaluate the old clocks after removing known transits. Use training
            # quarters only to pick the strongest remaining competing wave.
            fixed = []
            for row in old:
                r = {x: row[x] for x in ["kic", "sign", "rank", "p", "e", "width"]}
                m, _ = competing(a, r)
                r.update(
                    z=row["seed"],
                    harmonic=m,
                    residual=score(remove(a, r, m), r),
                    **summarize(parts(a, r, int(r["sign"]))[0]),
                )
                fixed.append(r)
            redo = search(a, star)
            rows = []
            for label, v in [("fixed", fixed), ("new", redo)]:
                result, _ = judge(k, b, c, v)
                for i, (x, y) in enumerate(zip(result, v)):
                    rows.append(
                        dict(
                            kind=label,
                            **x,
                            was=old[i]["passed"] if label == "fixed" else "",
                            training=y["stat"],
                        )
                    )
            write(str(f), rows)
        x = source(str(f))
        output += x
        print(k, len(output), sum(int(y["passed"]) for y in x), flush=True)
    write("rimremove.csv", output)


if __name__ == "__main__":
    run()
