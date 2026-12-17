"""Locate small dips with only the recurrence, flux cuts and local lines."""

from pathlib import Path
import csv
import numpy as np
from scipy.stats import median_abs_deviation as mad

base = Path(__file__).resolve().parent
sectors = (16, 52, 56, 57, 58, 59, 76, 78, 79, 82, 83, 84, 85, 86)
epoch = 2318.69
period = 27.9332


def read(f):
    path = Path(f)
    with (path if path.exists() else base / f).open() as g:
        return list(csv.DictReader(g))


def write(f, a):
    with open(f, "w", newline="") as fp:
        w = csv.DictWriter(fp, list(a[0]))
        w.writeheader()
        w.writerows(a)


def flux(s, k, cycle=None):
    f = next(r["name"] for r in read("cmdra_files.csv") if int(r["sector"]) == s)
    with np.load(Path("compact109") / (f + ".npz")) as h:
        t = h["t"]
        y = h["y"][:, 1 if k == "sap" else 0].astype(float)
    n = round((np.median(t) - epoch) / period)
    if cycle is not None:
        n = cycle
    c = epoch + n * period
    invalid = t[np.abs(y) > 15500]
    ok = np.searchsorted(invalid, t + 0.009) == np.searchsorted(invalid, t - 0.009)
    ok &= abs(t - c) < 0.5
    return (t[ok] - c) * 1440, y[ok], n, c


def locate(t, y, sign):
    sigma = mad(np.diff(y)[np.diff(t) < 2.5], scale="normal") / np.sqrt(2)
    scores = []
    for w in [26, 42, 58, 76, 96]:
        for m in range(60, 481, 2):
            x = t - sign * m
            # Compare with equally long reference spans on both sides.
            use = (abs(x) < 1.5 * w + 6) & (abs(abs(x) - w / 2) > 3)
            local = x[use]
            mid = abs(local) < w / 2
            if min(sum(mid), sum(local < -w / 2), sum(local > w / 2)) < 0.30 * w:
                continue
            z = y[use]
            # A shared slope with a separate intercept inside the dip.
            D = np.column_stack([np.ones(len(z)), local / w, -mid.astype(float)])
            a = np.linalg.pinv(D)
            v = a @ z
            for j in range(2):
                resid = z - D @ v
                v += a @ np.clip(resid, -2.5 * sigma, 2.5 * sigma)
            err = sigma * np.linalg.norm(a[2])
            scores.append((v[2] / err, sign * m, w, v[2], sigma, len(z)))
    return max(scores)


def run():
    rows = []
    for key in ["sap", "pdc"]:
        for s in sectors:
            t, y, n, c = flux(s, key)
            for sign in [-1, 1]:
                score, m, w, depth, sigma, count = locate(t, y, sign)
                rows.append(
                    dict(
                        key=key,
                        sector=s,
                        cycle=n,
                        mid=c,
                        side=sign,
                        delta=m,
                        obs=c + m / 1440,
                        width=w,
                        depth=depth,
                        score=score,
                        sigma=sigma,
                        n=count,
                    )
                )
            print(
                key,
                s,
                *[r["delta"] for r in rows[-2:]],
                *[round(r["score"], 1) for r in rows[-2:]],
                flush=True,
            )
    write("cminputs.csv", rows)


if __name__ == "__main__":
    run()
