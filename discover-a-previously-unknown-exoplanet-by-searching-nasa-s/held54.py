"""Score frozen predictions without period refinement on earliest sectors only."""

from extended import eligible, split, inputs, Path, product
from resonant import fits, local, np, write, D
from companions import prepare
import csv

base = Path(__file__).parent


def check(row, records):
    k, masks, _, _ = inputs(row)
    _, held = split(row)
    cache = []
    for f in held:
        t, y, s = prepare(product(f), masks)
        cache.append((t, y, s))
    results = []
    for r in records:
        p, e, d, sign = [
            float(r[key]) for key in ("period", "epoch", "duration", "sign")
        ]
        scores = []
        for a in cache:
            t = a[0]
            n = np.arange(np.ceil((t[0] - e) / p), np.floor((t[-1] - e) / p) + 1)
            if not len(n):
                continue
            centers = e + n * p
            # Estimate robust scale mostly from a regular 24-minute grid in this sector.
            times = np.r_[np.arange(t[0], t[-1], 1 / 60), centers]
            z = local(a, times, d)[-len(n) :] * sign
            scores.extend(z[z != 0])
        m = len(scores)
        stat = sum(scores) / np.sqrt(max(m, 1))
        drop = (sum(scores) - max(scores, default=0)) / np.sqrt(max(m - 1, 1))
        good = float(r["score"]) >= 5.5 and m >= 5 and stat >= 3 and drop >= 2
        results.append(
            dict(
                **r,
                held_n=m,
                held_pos=sum(v > 0 for v in scores),
                held_score=stat,
                drop=drop,
                passes=int(good),
            )
        )
    return results


if __name__ == "__main__":
    pred = list(csv.DictReader((base / "predictions54.csv").open()))
    assert len(pred) == 540
    rows = []
    for r in eligible:
        k = r.split()[0]
        v = check(r, [q for q in pred if q["tic"] == k])
        assert len(v) == 10
        rows.extend(v)
        print(
            k,
            round(max(a["held_score"] for a in v), 2),
            sum(a["passes"] for a in v),
            flush=True,
        )
        write("held54.csv", rows)
    for sign in ("1", "-1"):
        a = [v for v in rows if v["sign"] == sign]
        print(
            "sign",
            sign,
            "all",
            len(a),
            "eligible",
            sum((float(v["score"]) >= 5.5 and v["held_n"] >= 5) for v in a),
            "passed",
            sum(v["passes"] for v in a),
        )
