"""Check the directions of the two apparent shifts using the SPOC aperture centroids."""

from motion import loadfile, measure, summary, glob, np
from blend import short, long

data = [loadfile(f) for f in sorted(glob.glob("*146282666*lc.fits"))]
for e, p, d in [short, long]:
    for method in [0, 1, 2]:
        q = []
        for s, a in data:
            z = measure(a, p, e, d, method)
            if z.size:
                z = z[z[:, 0] != (10 if p < 15 else 100)]
                if len(z):
                    if method == 2:
                        print(s, z.round(2))
                    q.append(z)
        print(
            "period,order,n,mean,standard error (raw ppm, corrected ppm, east mas, north mas)",
            p,
            method,
            end=" ",
        )
        summary(np.vstack(q))
