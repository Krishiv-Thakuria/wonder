"""Check every subsequent published orbit against the earlier Gaia G-band sample."""

from cmnext import fits
from cmspan import depth, np
from cmwindow import source, write

rows = [v for v in source("cmgrank.csv") if v["k"] == "0"]
t = np.array([float(v["btjd"]) for v in rows])
v = []
for name, r in fits():
    signal = depth(t, r, 0.025).sum(0)
    for i in np.flatnonzero(signal > 0):
        row = rows[i]
        v.append(
            dict(
                path=name,
                transit=row["transit"],
                btjd=t[i],
                depth_tess=signal[i],
                rank=row["rank"],
                n=row["n"],
                observed_g=row["ppm"],
                error_g=row["err_ppm"],
            )
        )
    print(name, (signal > 0).sum(), np.round(signal[signal > 0]))
write("cmoldgaia.csv", v)
