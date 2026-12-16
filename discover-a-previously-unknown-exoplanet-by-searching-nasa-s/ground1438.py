"""Forced PSF comparison between ZTF cutouts of the faint star and matched controls."""

from ztf1438 import Path, np, ra, dec, csv, fits, write
from astropy.wcs import WCS
import sys


def extract(f, degree, beta, *, image=None):
    h = fits.getheader(f)
    y = fits.getdata(f).astype(float) if image is None else image
    x0, y0 = WCS(h).all_world2pix(ra, dec, 0)
    width = h["SEEING"] / 3600 / np.sqrt(abs(np.linalg.det(WCS(h).pixel_scale_matrix)))
    a = width / 2 / np.sqrt(2 ** (1 / beta) - 1)
    v, u = np.indices(y.shape)
    u, v = u - x0, v - y0
    r2 = u * u + v * v
    keep = (r2 <= 5.8**2) & np.isfinite(y)
    psf = (beta - 1) / (np.pi * a * a) * (1 + r2 / a**2) ** (-beta)
    X = np.column_stack(
        [psf[keep], np.ones(keep.sum()), u[keep], v[keep]]
        + [z[keep] for z in (u * u, u * v, v * v)][: 3 * (degree - 1)]
    )
    z = y[keep]
    ok = np.ones(len(z), bool)
    for _ in range(3):
        c = np.linalg.lstsq(X[ok], z[ok], rcond=None)[0]
        r = z - X @ c
        sig = max(1.0, 1.4826 * np.median(abs(r[ok] - np.median(r[ok]))))
        ok &= abs(r) < 5 * sig
    err = sig * np.sqrt(np.linalg.pinv(X[ok].T @ X[ok])[0, 0])
    factor = 10 ** (0.4 * (20 - h["MAGZP"]))
    return c[0] * factor, err * factor


def paired(a):
    for prefix in ["nominal", "linear", "wings"]:
        for band in ["zr", "zi", "zg", "red", "all"]:
            pairs = []
            for test, ref in zip(a[::2], a[1::2]):
                assert test["pair"] == ref["pair"] and test["sample"] == "test"
                if band not in ["all", test["filtercode"]] and not (
                    band == "red" and test["filtercode"] != "zg"
                ):
                    continue
                if max(abs(float(test["dt"])), abs(float(test["old"]))) > 30:
                    continue
                pairs.append(
                    [
                        test[prefix],
                        ref[prefix],
                        test[prefix + "_err"],
                        ref[prefix + "_err"],
                    ]
                )
            if len(pairs) < 2:
                continue
            t, r, dt, dr = np.array(pairs).T
            w = 1 / (dt * dt + dr * dr)
            w /= w.sum()
            # Recompute paired ratios by resampling full nights. Denominator is the reference, retain non-detections.
            nights = [
                v["filefracday"][:8]
                for v in a[::2]
                if (
                    band in ["all", v["filtercode"]]
                    or (band == "red" and v["filtercode"] != "zg")
                )
                and max(abs(float(v["dt"])), abs(float(v["old"]))) <= 30
            ]
            dates, idx = np.unique(nights, return_inverse=True)
            rng = np.random.default_rng(1438)
            count = rng.multinomial(
                len(dates), np.ones(len(dates)) / len(dates), size=10000
            )
            x = count @ np.bincount(idx, weights=w * t)
            y = count @ np.bincount(idx, weights=w * r)
            loss = 1 - x / y
            print(
                prefix,
                band,
                len(t),
                len(dates),
                "flux",
                round(w @ t, 3),
                round(w @ r, 3),
                "loss",
                round(1 - w @ t / (w @ r), 3),
                "percentiles",
                np.round(np.percentile(loss, [2.5, 50, 97.5]), 3),
                "unweighted",
                round(1 - t.sum() / r.sum(), 3),
                flush=True,
            )


def main():
    tab = list(csv.DictReader(open("pairs1438.csv")))
    out = []
    for i in range(0, len(tab), 2):
        group = tab[i : i + 2]
        files = [Path("stamps", r["filefracday"] + ".fits") for r in group]
        if not all(f.exists() for f in files):
            if "--partial" in sys.argv:
                continue
            raise FileNotFoundError(files)
        for r, f in zip(group, files):
            for name, d, b in [
                ("nominal", 2, 3.5),
                ("linear", 1, 3.5),
                ("wings", 2, 2.5),
            ]:
                r[name], r[name + "_err"] = extract(f, d, b)
            out.append(r)
    write("ground1438.csv", out)
    paired(out)


if __name__ == "__main__":
    main()
