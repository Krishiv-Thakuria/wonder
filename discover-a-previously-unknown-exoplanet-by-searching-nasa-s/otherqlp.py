"""Inspect QLP data for selected archival matches."""

from hipqlp import check, np, glob, fits
import csv, sys
from pathlib import Path

base = Path(__file__).parent
cases = [
    ("400701350", [11, 12, 38, 39]),
    ("42748763", [38, 39, 65]),
    ("144651951", [4]),
]
table = "prior120.csv"
threshold = 2.6
if "--second" in sys.argv:
    cases = [("220347064", [13]), ("123320241", [97])]
    table = "prior240.csv"
    threshold = 2.55
if "--third" in sys.argv:
    cases = [("1312638", [5]), ("407576047", [12, 66])]
    table = "prior360.csv"
    threshold = 2.09
for k, shared in cases:
    row = next(
        r
        for r in csv.DictReader((base / table).open())
        if r["tic"] == k and float(r["sign"]) == 1 and float(r["old_local"]) > threshold
    )
    p, e, d = [float(row[x]) for x in ["period", "epoch", "width"]]
    for f in sorted(glob.glob("*0" + k + "*llc.fits")):
        a = fits.getdata(f, 1)
        s = int(f.split("_s0")[1].split("-")[0])
        print(k, s, "overlap" if s in shared else "separate", end=" ")
        for col in [
            "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
            "SAP_FLUX",
        ]:
            t = a["TIME"]
            y = a[col].astype(float)
            ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
            q = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, d)[:, 1]
            if len(q) == 1:
                print("single window", round(float(q[0]), 1), end=" ")
            if len(q) == 0:
                print("no coverage", end=" ")
            if len(q) > 1:
                print(
                    np.round(
                        [len(q), sum(q > 0), q.mean(), q.std(ddof=1) / np.sqrt(len(q))],
                        1,
                    ),
                    end=" ",
                )
        print()
