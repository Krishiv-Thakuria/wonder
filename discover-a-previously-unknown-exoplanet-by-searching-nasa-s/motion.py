"""Regress local centroid shifts against pointing, then rotate to a common sky frame."""

from rapid import trial, np, fits, glob
from astropy.wcs import WCS
from astropy.wcs import FITSFixedWarning
import warnings

warnings.filterwarnings("ignore", category=FITSFixedWarning)


def loadfile(f):
    with fits.open(f) as h:
        a = h[1].data
        raw = np.array(
            [
                a[x].astype(float)
                for x in [
                    "TIME",
                    "SAP_FLUX",
                    "PDCSAP_FLUX",
                    "MOM_CENTR1",
                    "MOM_CENTR2",
                    "POS_CORR1",
                    "POS_CORR2",
                ]
            ]
        ).T
        raw = raw[(a["QUALITY"] == 0) & np.isfinite(raw).all(1)]
        raw[:, 1:3] = 1e6 * (raw[:, 1:3] / np.median(raw[:, 1:3], axis=0) - 1)
        raw[:, 3:5] = (raw[:, 3:5] - np.median(raw[:, 3:5], axis=0)) @ (
            WCS(h[2].header).pixel_scale_matrix * 3600000
        ).T
        return h[0].header["SECTOR"], raw


def measure(raw, p, e, d, method=1):
    t = raw[:, 0]
    out = []
    for n in np.unique(np.rint((t - e) / p)):
        c = e + n * p
        sl = slice(*np.searchsorted(t, [c - 2.3 * d, c + 2.3 * d]))
        x, ap, cor, ra, dec, u, v = raw[sl].T
        x = (x - c) / d
        if min(sum(x < -0.85), sum(x > 0.85), sum(abs(x) < 0.35)) < 0.32 * d * 720:
            continue
        response = np.column_stack([ap, cor, ra, dec])
        matrix = np.column_stack(
            [1 + 0 * x, x]
            + ([u, v] if method else [])
            + ([u * u, u * v, v * v] if method == 2 else [])
            + [-np.clip((0.5 - abs(x)) / 0.17, 0, 1)]
        )
        keep = np.ones(len(x), bool)
        for _ in range(3):
            coef = np.linalg.lstsq(matrix[keep], response[keep], rcond=None)[0]
            r = response - matrix @ coef
            scales = 1.4826 * np.median(abs(r[keep]), axis=0)
            keep &= (abs(r) < 6 * scales).all(1)
        out.append([n, *coef[-1]])
    return np.array(out)


def summary(q):
    a = q[:, 1:]
    print(
        len(q), np.round(a.mean(0), 3), np.round(a.std(0, ddof=1) / np.sqrt(len(q)), 3)
    )


if __name__ == "__main__":
    data = [loadfile(f) for f in sorted(glob.glob("*381614400-*_lc.fits"))]
    p, e = trial[1]
    for method in [0, 1, 2]:
        q = []
        for s, a in data:
            z = measure(a, p, e, 0.12, method)
            if method == 1:
                print(s, end=" ")
                summary(z)
            q.append(z)
        print("all method", method, end=" ")
        summary(np.vstack(q))
    for offset in [p / 4, p / 2, 3 * p / 4]:
        print("control", offset / p, end=" ")
        summary(np.vstack([measure(a, p, e + offset, 0.12) for s, a in data]))
