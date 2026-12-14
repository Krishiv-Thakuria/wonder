"""Does the candidate companion have a measurable signal in the wings of the brighter star?"""

from ztf6257 import np, csv, Path, write
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import median_abs_deviation as mad


def locations(w, t):
    stars = [
        r
        for r in csv.DictReader(Path(__file__).with_name("nearby54.csv").open())
        if r["tic"] == "237204346"
    ][:2]
    years = (
        t - 388.5
    ) / 365.25  # Approximate elapsed years from Gaia epoch 2016.0, t in BTJD
    ra, dec, ua, ud = np.array(
        [[float(r[k]) for k in ["ra", "dec", "pmra", "pmdec"]] for r in stars]
    ).T
    x, y = w.all_world2pix(
        ra + years * ua / (3.6e6 * np.cos(np.radians(dec))), dec + years * ud / 3.6e6, 0
    )
    return x[0], y[0], x[1] - x[0], y[1] - y[0]


def phot(row, inner, beta, positions=locations, outer=12, simulation=None):
    fn = Path("stamps", row["filefracday"] + ".fits")
    a, h = fits.getdata(fn, header=True)
    x, y, u, v = positions(WCS(h), float(row["bjd"]))
    y0, x0 = np.indices(a.shape)
    r = np.hypot(x0 - x, y0 - y)
    cut = (r > inner) & (r <= outer) & np.isfinite(a) & (a < 13000)
    z = a[cut].astype(float)
    if simulation is not None:
        z = simulation(z, h, x0[cut] - x - u, y0[cut] - y - v)
    r = r[cut]
    inc = x0[cut] - x
    dec = y0[cut] - y
    ph = np.arctan2(dec, inc)
    scale = float(row["seeing"]) / 1.012 / (2 * np.sqrt(2 ** (1 / beta) - 1))
    H = [np.ones(len(r)), inc, dec]
    for power in [1.5, 3.0, 5.0]:
        H.append((6 / r) ** power)
    for l in [1, 2, 3, 4]:
        for q in [np.cos(l * ph), np.sin(l * ph)]:
            H.extend([q * (6 / r) ** 3, q * (6 / r) ** 5])
    for j in range(8):
        angle = j * np.pi / 4
        xc = u * np.cos(angle) - v * np.sin(angle)
        yc = u * np.sin(angle) + v * np.cos(angle)
        dist = (inc - xc) ** 2 + (dec - yc) ** 2
        H.append((beta - 1) / (np.pi * scale**2) * (1 + dist / scale**2) ** (-beta))
    X = np.column_stack(H)
    # The empirical halo model cannot account for CCD saturation columns and reflections.
    w = 1 / np.sqrt(np.maximum(40, z))
    keep = np.ones(len(z), bool)
    for _ in range(5):
        mat = X[keep] * w[keep, None]
        b = np.linalg.lstsq(mat, (z * w)[keep], rcond=None)[0]
        resid = (z - X @ b) * w
        s = mad(resid[keep], scale="normal")
        keep &= abs(resid) < 5 * s
    cal = 10 ** (0.4 * (20 - h["MAGZP"]))
    flux = b[-8:] * cal
    err = np.sqrt(np.diag(np.linalg.pinv(mat.T @ mat))[-8:]) * cal * s
    return dict(
        **row,
        inner=inner,
        beta=beta,
        clipped=len(keep) - sum(keep),
        sigma=err[0],
        **{"flux" + str(j): f for j, f in enumerate(flux)},
    )


if __name__ == "__main__":
    rows = list(csv.DictReader(open("pairs6257.csv")))
    out = []
    for inner, beta in [(4.2, 3.0), (4.7, 3.0), (4.2, 2.25)]:
        sub = []
        for r in rows:
            if not Path("stamps", r["filefracday"] + ".fits").exists():
                continue
            sub.append(phot(r, inner, beta))
        out.extend(sub)
        for band in ["zr", "zg"]:
            a = [r for r in sub if r["filtercode"] == band]
            get = lambda role: {r["pair"]: r for r in a if r["role"] == role}
            test, control = get("test"), get("control")
            keys = sorted(set(test) & set(control))
            if not keys:
                continue
            f = np.array(
                [
                    [[group[i]["flux" + str(j)] for j in range(8)] for i in keys]
                    for group in (test, control)
                ]
            )
            print(
                inner,
                beta,
                band,
                len(keys),
                "median test and control, flux in units of mag 20",
                np.median(f, axis=1).round(2),
                flush=True,
            )
            diff = f[1] - f[0]
            print(
                "paired diff mean and se",
                diff.mean(0).round(2),
                (diff.std(0, ddof=1) / np.sqrt(len(keys))).round(2),
                flush=True,
            )
    write("halo6257.csv", out)
