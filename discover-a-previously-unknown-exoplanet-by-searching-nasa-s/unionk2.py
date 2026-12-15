"""Count the fixed primary and supplemental predictions without opening TESS files."""

from auditk2 import read, root, hashlib, sys, Path, collections


def summary(folder):
    hosts = read(root / "twohosts.csv")
    mapping = {r["epic"]: r["tic"] for r in hosts}
    for mode, file in [
        ("initial", "k2predictions.csv"),
        ("repeated", "driftforecast.csv"),
    ]:
        a = read(folder / file)
        bystar = collections.defaultdict(list)
        tally = collections.Counter()
        for q in a:
            k, s, j = q["epic"], int(q["sign"]), int(q["rank"])
            assert s in (-1, 1) and q["tic"] == mapping[k]
            periods = bystar[k, s]
            assert 1 <= j == len(periods) + 1 <= 8
            p = float(q["period"])
            assert 0.81999 < p <= 22.001 and int(q["cycles"]) >= 6
            score = float(q["k2_score"])
            assert (
                abs(0.5 * (float(q["k2_corrected"]) + float(q["k2_pointing"])) - score)
                < 0.000021
            )
            assert all(
                abs(p / other - 1) >= 0.001 - 1e-11 and strength >= score
                for other, strength in periods
            )
            periods.append((p, score))
            if j == 1:
                d = p / (12 * 0.020433603)
                tally[s, "n"] += 1
                tally[s, "near"] += int(abs(d / round(d) - 1) < 0.002)
                tally[s, "high"] += int(score >= 8)
                tally[s, "high_near"] += int(
                    score >= 8 and abs(d / round(d) - 1) < 0.002
                )
        print(mode, len(a), "fields", len({v["epic"] for v in a}))
        print("omitted", sorted(set(mapping) - {v["epic"] for v in a}))
        print("top predictions, near, high, high near")
        for side in (1, -1):
            print(side, *(tally[side, v] for v in ("n", "near", "high", "high_near")))
        print(file, hashlib.sha256((folder / file).read_bytes()).hexdigest())
    for name in ("controlsk2", "driftcontrol"):
        b = read(folder / (name + ".csv"))
        print(
            name,
            len(b),
            *[
                sum(int(v[col]) for v in b)
                for col in (
                    "first_period",
                    "any_period",
                    "first_overlap",
                    "any_overlap",
                )
            ],
        )


if __name__ == "__main__":
    summary(Path() if "--local" in sys.argv else root)
