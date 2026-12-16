"""Check the longer-period forecasts and reproduce held scores from individual windows."""

from pathlib import Path
import csv, sys, math
from collections import Counter, defaultdict


def rows(stem):
    f = Path(stem + ".csv")
    with (f if f.exists() else Path(__file__).parent / f).open() as h:
        return list(csv.DictReader(h))


def key(r):
    return (r["kic"], r["sign"], r["rank"])


def review(held=False):
    allrows = []
    controls = []
    ref = []
    for b in range(1, 6):
        fields = rows(f"dawn{b:02}_fields")
        v = rows("farpred" + str(b))
        u = rows("farcontrol" + str(b))
        controls += u
        assert Counter(r["kic"] for r in v) == {r["kic"]: 8 for r in fields}
        assert len(set(key(r) for r in v)) == len(v)
        assert all(48 <= float(r["p"]) <= 350 and int(r["n"]) >= 3 for r in v)
        if not held:
            allrows += v
            continue
        test = rows("farheld" + str(b))
        assert [key(r) for r in v] == [key(r) for r in test]
        idx = defaultdict(list)
        for item in rows("fardates" + str(b)):
            idx[key(item)].append(item)
        for p, r in zip(v, test):
            assert all(p[k] == r[k] for k in p)
            a = idx[key(r)]
            n = len(a)
            q = len(set(t["q"] for t in a))
            sign = int(r["sign"])
            pos = sum(min(sign * float(t[k]) for k in ["zc", "za"]) > 0 for t in a)
            assert (
                n == int(r["held_n"])
                and q == int(r["held_q"])
                and pos == int(r["held_positive"])
            )
            if n:
                score = []
                for k in ["zc", "za"]:
                    x = [sign * float(t[k]) for t in a]
                    score.extend(
                        [
                            sum(x) / math.sqrt(n),
                            (sum(x) - max(x)) / math.sqrt(max(1, n - 1)) + 1.5,
                        ]
                    )
                assert abs(min(score) - float(r["held"])) < 1.0e-6
            p0 = min(1, 317 * 8 * (1 + int(r["ge"])) / 131073)
            assert abs(p0 - float(r["adjust"])) < 1.0e-10
            ok = (
                float(r["training"]) >= 4.5
                and int(r["positive"]) >= 0.65 * int(r["n"])
                and int(r["quarters"]) >= 2
            )
            assert int(ok) == int(r["trainpass"])
            good = (
                ok
                and q >= 2
                and pos >= 0.65 * n
                and float(r["held"]) >= 4.25
                and p0 <= 0.05
            )
            assert int(good) == int(r["passed"])
        allrows += test
        ref += rows("farctest" + str(b))
    print(
        "catalog controls",
        len(controls) // 8,
        "training hits",
        sum(int(r["hit"]) for r in controls),
    )
    if held:
        print(
            "control passes",
            sum(int(r["passed"]) * int(r["hit"]) for r in ref),
            "extra",
            sum(int(r["passed"]) * (1 - int(r["hit"])) for r in ref),
        )
    print("systems", len(allrows) // 8, "predictions", len(allrows))
    for j in ("1", "-1"):
        use = [
            r
            for r in allrows
            if r["sign"] == j
            and float(r["training"]) >= 4.5
            and int(r["positive"]) >= 0.65 * int(r["n"])
            and int(r["quarters"]) >= 2
        ]
        print("sign", j, "eligible", len(use))
        if held:
            print("passes", sum(int(r["passed"]) for r in use))
            for r in sorted(use, key=lambda r: (float(r["adjust"]), -float(r["held"])))[
                :3
            ]:
                print(
                    r["kic"],
                    r["p"],
                    r["held_n"],
                    round(float(r["held"]), 2),
                    round(float(r["adjust"]), 5),
                    r["catalog"],
                )


if __name__ == "__main__":
    review("--held" in sys.argv)
