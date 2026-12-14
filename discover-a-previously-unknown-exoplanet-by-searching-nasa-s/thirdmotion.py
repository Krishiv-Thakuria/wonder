"""Check four retrospective coincidences in cohort three with aperture centroids and flux."""

from motion import np, summary, loadfile, glob, measure
from pathlib import Path
import csv

for k in ["158569305", "447598969", "407576047", "1312638"]:
    r = next(
        r
        for r in csv.DictReader((Path(__file__).parent / "prior360.csv").open())
        if r["tic"] == k
        and float(r["sign"]) == 1
        and float(r["old_local"]) > 2.09
        and float(r["old_scatter"]) > 2.1
    )
    p, e, d = map(float, [r[z] for z in ["period", "epoch", "width"]])
    print(k, p, e, d)
    for path in ["", "prior/"]:
        q = []
        waves = []
        for f in sorted(glob.glob(path + "*0" + k + "-*lc.fits")):
            s, a = loadfile(f)
            z = measure(a, p, e, d)
            if z.size:
                q.append(z)
            t, ap, y = a[:, :3].T
            ph = ((t - e) / p + 0.5) % 1 - 0.5
            good = (abs(ph) > 0.80 * d / p) & (abs(y) < 5 * np.median(abs(y)))
            X = np.column_stack(
                (
                    np.ones(len(t)),
                    *[
                        fn(2 * np.pi * j * ph)
                        for j in [1, 2]
                        for fn in [np.cos, np.sin]
                    ],
                )
            )
            # Does the fitted out-of-transit pattern also reach a minimum near phase zero?
            beta = np.linalg.lstsq(X[good], y[good], rcond=None)[0]
            waves.append([s, *beta[1:]])
        if q:
            summary(np.vstack(q))
        print("sector, cos1, sin1, cos2, sin2 in ppm", np.round(waves, 1))
