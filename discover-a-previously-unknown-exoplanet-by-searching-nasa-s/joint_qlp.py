"""Score predictions at QLP epochs not shared with the long baseline two-minute data."""

import csv, sys
from pathlib import Path
from hipqlp import np, fits, check
from measure import write

base = Path(__file__).parent


def verify(hi):
    old = (base / "oldfiles.txt").read_text().splitlines()
    rows = []
    for line in (base / f"follow{hi}.txt").read_text().splitlines():
        k = line.split()[0]
        r = next(
            r
            for r in csv.DictReader(open(base / f"checks{hi}.csv"))
            if r["tic"] == k and float(r["sign"]) == 1
        )
        p, e, d = [float(r[z]) for z in ("period", "epoch", "width")]
        prior = {
            int(f.split("-")[1][1:]) for f in old if int(f.split("-")[2]) == int(k)
        }
        for name in sorted(Path(".").glob("*0" + k + "*llc.fits")):
            sector = int(name.name.split("_s0")[1].split("-")[0])
            if sector in prior:
                continue
            a = fits.getdata(name, 1)
            for col in [
                "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
                "SAP_FLUX",
            ]:
                t, y = a["TIME"], a[col].astype(float)
                ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
                if sum(ok) < 100:
                    continue
                q = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, d)
                print(
                    k,
                    sector,
                    col,
                    len(q),
                    np.round(q[:, 1].mean(), 1) if len(q) else "-",
                )
                for n, z in q:
                    rows.append(
                        dict(tic=k, sector=sector, cycle=int(n), col=col, depth=z)
                    )
    if rows:
        write(f"qlp{hi}.csv", rows)


if __name__ == "__main__":
    verify(sys.argv[1])
