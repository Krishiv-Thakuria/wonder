"""Pointing sensitivity and profile checks for secondary leads."""

from motion import *
from pathlib import Path
import csv

for k in ["139829027", "220347064", "343403758", "123320241"]:
    r = next(
        r
        for r in csv.DictReader((Path(__file__).parent / "prior240.csv").open())
        if r["tic"] == k and float(r["sign"]) == 1 and float(r["old_local"]) > 2.55
    )
    p, e, d = [float(r[z]) for z in ["period", "epoch", "width"]]
    for path in ["", "prior/"]:
        q = []
        phase = []
        flux = []
        for f in sorted(glob.glob(path + "*0" + k + "-*lc.fits")):
            s, a = loadfile(f)
            z = measure(a, p, e, d)
            if len(z):
                q.append(z)
            phase.extend((a[:, 0] - e + p / 2) % p / p - 0.5)
            flux.extend(a[:, 2])
        if q:
            print(k, path, p)
            summary(np.vstack(q))
            print(
                "fold",
                np.round(
                    [
                        np.median(np.array(flux)[abs(np.array(phase) - j) < 0.025])
                        for j in np.arange(-0.475, 0.5, 0.05)
                    ]
                ),
            )
