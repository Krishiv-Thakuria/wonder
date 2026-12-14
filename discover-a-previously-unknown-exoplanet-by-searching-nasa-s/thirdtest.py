"""Compare fixed recent predictions to QLP flux and raw flux in earlier sectors."""

from hipqlp import check, np, glob, fits
import csv
from pathlib import Path
from motion import loadfile, measure, summary

base = Path(__file__).parent
for line in (base / "thirdsky.txt").read_text().splitlines():
    k = line.split()[0]
    row = next(
        r
        for r in csv.DictReader(open(base / "cohort360.csv"))
        if r["tic"] == k and float(r["sign"]) == 1
    )
    p, e, d = [float(row[x]) for x in ["period", "epoch", "width"]]
    print(k, p, e, d)
    series = [loadfile(f)[1] for f in sorted(glob.glob("*0" + k + "-*lc.fits"))]
    if series:
        for order in [0, 1, 2]:
            q = [measure(a, p, e, d, order) for a in series]
            print("motion", order, end=" ")
            summary(np.vstack([r for r in q if r.size]))
    for raw in [False, True]:
        rows = []
        for f in sorted(glob.glob("*0" + k + "*llc.fits")):
            a = fits.getdata(f, 1)
            s = int(f.split("_s0")[1].split("-")[0])
            col = (
                "SAP_FLUX"
                if raw
                else ("KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX")
            )
            t, y = a["TIME"], a[col].astype(float)
            ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
            if ok.sum() < 20:
                continue
            z = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, d)
            if len(z):
                print(s, col, len(z), round(z[:, 1].mean(), 1))
                rows.extend(z)
        if rows:
            v = np.array(rows)[:, 1]
            print(
                "raw",
                raw,
                "count,pos,depth,se",
                len(v),
                sum(v > 0),
                round(v.mean(), 1),
                round(v.std(ddof=1) / np.sqrt(len(v)), 1),
            )
