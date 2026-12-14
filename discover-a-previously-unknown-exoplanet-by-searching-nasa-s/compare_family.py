"""Compare the complete period-ratio search across fields with randomized surveys."""

from pathlib import Path
from measure import write
import csv
import sys


def main():
    files = sorted(Path("family").glob("*.csv"))
    if "--partial" not in sys.argv:
        assert len(files) == 29
    assert files
    values = []
    for f in files:
        rows = list(csv.DictReader(f.open()))
        assert len(rows) == 130
        assert len(set((r["rep"], r["sign"]) for r in rows)) == 130
        values += rows
    write("field_trials.csv", values)
    summary = []
    for rep in range(65):
        for sign in [1, -1]:
            a = [r for r in values if int(r["rep"]) == rep and int(r["sign"]) == sign]
            assert len(a) == len(files)
            summary.append(max(a, key=lambda r: float(r["score"])))
    write("survey_trials.csv", summary)
    for sign in [1, -1]:
        a = [v for v in summary if int(v["sign"]) == sign]
        print("actual", a[0])
        s = float(a[0]["score"])
        print("strongest control", max(a[1:], key=lambda r: float(r["score"])))
        print("above", sum(float(v["score"]) >= s for v in a[1:]), "of 64")
    print("fields", len(files))
    for v in sorted(
        [r for r in values if r["rep"] == "0"], key=lambda r: -float(r["score"])
    )[:6]:
        print(v["tic"], v["sign"], v["score"], v["period"])


if __name__ == "__main__":
    main()
