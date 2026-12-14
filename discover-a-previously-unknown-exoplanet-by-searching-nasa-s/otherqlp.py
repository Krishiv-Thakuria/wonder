"""Inspect QLP data for three weaker archival matches from the initial cohort."""

from hipqlp import check, np, glob, fits
import csv
from pathlib import Path

base = Path(__file__).parent
for k, shared in [
    ("400701350", [11, 12, 38, 39]),
    ("42748763", [38, 39, 65]),
    ("144651951", [4]),
]:
    row = next(
        r
        for r in csv.DictReader((base / "prior120.csv").open())
        if r["tic"] == k and float(r["sign"]) == 1 and float(r["old_local"]) > 2.6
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
            if len(q) > 1:
                print(
                    np.round(
                        [len(q), sum(q > 0), q.mean(), q.std(ddof=1) / np.sqrt(len(q))],
                        1,
                    ),
                    end=" ",
                )
        print()
