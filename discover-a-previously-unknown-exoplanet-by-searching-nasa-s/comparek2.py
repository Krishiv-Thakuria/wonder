"""Run the two recovery checks on the same known systems without exposing a period to the search."""

from k2search import read, base, Path, write
from blindk2 import compare, recover, selected
from driftk2 import run
import sys

early = set(
    "211319617 211355342 211359660 211391664 211399359 211401787 211418729 211442297 211490999 211491383 211509553 211525389 211539054 211579112 211594205 212154564".split()
)


def controls(row, supplemental):
    k = row["epic"]
    f = Path("driftcontrol" if supplemental else "known_k2", k + ".csv")
    if f.exists():
        a = read(f)
    else:
        a = run(row, True) if supplemental else recover(row)
    diag = compare(row, a)
    out = []
    for v in a:
        if int(v["sign"]) != 1:
            continue
        q = compare(row, [v])
        out.append(
            dict(
                star=row["star"],
                method="repeated" if supplemental else "initial",
                **v,
                period_hit=q["first_period"],
                overlap_hit=q["first_overlap"],
                timing_ratio=q["timing_ratio"],
            )
        )
    assert len(out) <= 8
    for label in ("period", "overlap"):
        assert max(v[label + "_hit"] for v in out) == diag["any_" + label]
    return out


def verify(rows):
    for method in ["initial", "repeated"]:
        a = [r for r in rows if r["method"] == method]

        def hits(col, first):
            return {
                r["epic"]
                for r in a
                if int(r[col]) and (not first or int(r["rank"]) == 1)
            }

        print(
            method,
            len(set(v["epic"] for v in a)),
            *[
                len(hits(col, first))
                for col in ["period_hit", "overlap_hit"]
                for first in [True, False]
            ],
        )
        for q in a:
            assert bool(int(q["overlap_hit"])) == (float(q["timing_ratio"]) <= 1)
    for k in sorted({r["epic"] for r in rows}):
        both = [r for r in rows if r["epic"] == k]
        flags = [
            tuple(
                [r["rank"] for r in both if r["method"] == m and int(r["overlap_hit"])]
            )
            for m in ("initial", "repeated")
        ]
        if flags[0] != flags[1]:
            print(both[0]["star"], flags)


if __name__ == "__main__":
    allfields = "--all" in sys.argv
    file = "pairsk2.csv" if allfields else "earlypair.csv"
    if "--offline" in sys.argv:
        verify(read(base / file))
    else:
        results = []
        for r in read(base / "twohosts.csv"):
            if not selected(r) or (not allfields and r["epic"] not in early):
                continue
            for alt in (False, True):
                results.extend(controls(r, alt))
        write(file, results)
        verify(results)
