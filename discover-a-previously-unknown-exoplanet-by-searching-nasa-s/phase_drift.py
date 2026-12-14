"""Retrospective period adjustment at fixed recent epoch and width in earlier QLP data."""

from thirdtest import base, csv, np, glob, fits
from scipy.ndimage import median_filter
from astropy.timeseries import LombScargle


def earlier(k):
    out = []
    for f in sorted(glob.glob("*0" + k + "*llc.fits")):
        a = fits.getdata(f, 1)
        t = a["TIME"]
        col = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        y = a[col].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
        t = t[ok]
        y = y[ok] / np.median(y[ok])
        step = np.median(np.diff(t))
        z = 1e6 * (y - median_filter(y, 2 * int(0.55 / step) + 1))
        noise = 1.4826 * np.median(abs(z))
        use = abs(z) < 6 * noise
        out.append(np.array([t[use], z[use], z[use] * 0 + noise]))
    return np.hstack(out)


for line in (base / "thirdsky.txt").read_text().splitlines():
    k = line.split()[0]
    row = next(
        r
        for r in csv.DictReader(open(base / "cohort360.csv"))
        if r["tic"] == k and float(r["sign"]) == 1
    )
    p, e, d = [float(row[x]) for x in ["period", "epoch", "width"]]
    t, y, s = earlier(k)
    n = np.rint((t - e) / p)
    w = s**-2

    def scan(per):
        x = t - e - n * per
        inside = abs(x) < 0.43 * d
        outside = (abs(x) > 0.8 * d) & (abs(x) < 2 * d)

        def mean(i):
            return (y[i] * w[i]).sum() / w[i].sum()

        depth = mean(outside) - mean(inside)
        return depth / np.sqrt(1 / w[inside].sum() + 1 / w[outside].sum()), depth

    grid = p + np.linspace(-0.0009, 0.0009, 901)
    z = np.array([scan(u) for u in grid])
    i = z[:, 0].argmax()
    print(
        k,
        "nominal",
        z[450].round(1),
        "best",
        grid[i],
        z[i].round(1),
        "bright",
        z[:, 0].min(),
    )
    per = grid[i]
    for v in [p, per]:
        phase = ((t - e) / v + 0.5) % 1 - 0.5
        print(
            "profile",
            np.round(
                np.histogram(phase, 51, (-0.5, 0.5), weights=w * y)[0]
                / np.histogram(phase, 51, (-0.5, 0.5), weights=w)[0]
            ),
        )
        L = LombScargle(t, y, s)
        print("harmonics", (L.power(np.arange(1, 11) / v) * len(y)).round(1))
