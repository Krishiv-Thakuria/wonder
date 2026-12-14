"""Search additional periods after masking catalogued transits."""

from hosts import toi
from measure import load, write, np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from scipy.stats import binned_statistic
import sys


def prepare(k, window=1.0, flux=2):
    a = load(k)
    parts = []
    for s in sorted(set(a[:, 1])):
        t, _, y = a[a[:, 1] == s][:, [0, 1, flux]].T
        keep = np.ones(len(t), bool)
        for r in toi[k]:
            p = float(r["Period (days)"] or 0)
            if p <= 0:
                continue
            d = float(r["Duration (hours)"] or 2) / 24
            ep = float(r["Epoch (BJD)"] or 0) - 2457000
            keep &= abs((t - ep + p / 2) % p - p / 2) > max(0.05, d)
        t = t[keep]
        y = y[keep]
        if len(t) < 500:
            continue
        edges = np.arange(t.min(), t.max() + 1 / 144, 1 / 144)
        x, z = [binned_statistic(t, u, "median", bins=edges)[0] for u in (t, y)]
        valid = np.isfinite(z)
        z = z[valid]
        x = x[valid]
        z -= median_filter(z, int(window * 144) // 2 * 2 + 1, mode="reflect")
        sig = 1.4826 * np.median(abs(z - np.median(z)))
        good = (z < 5 * sig) & (z > -15 * sig)
        parts.append(
            np.column_stack((x[good], z[good], x[good] * 0 + sig, x[good] * 0 + s))
        )
    return np.vstack(parts)


def search(k):
    a = prepare(k)
    a = a[np.argsort(a[:, 0])]
    t, y, dy, s = a.T
    # Keep the last sector out of the frequency scan.
    held = s == s.max()
    sel = ~held
    b = BoxLeastSquares(t[sel], y[sel], dy[sel])
    period = 1 / np.arange(1 / 18, 1 / 0.72, 0.008 / np.ptp(t[sel]))
    q = b.power(period, [0.05, 0.08, 0.12, 0.16], oversample=7)
    best = []
    for i in np.argsort(-q.power):
        p = q.period[i]
        d = q.duration[i]
        t0 = q.transit_time[i]
        if any(abs(p - r["period"]) / p < 0.005 for r in best):
            continue
        x = abs((t - t0 + p / 2) % p - p / 2)
        transit = x < d / 2

        def check(m):
            hit = transit & m
            n = len(set(np.rint((t[hit] - t0) / p)))
            if not n:
                return n, 0.0, 0.0
            dep = np.median(y[m & ~transit]) - np.mean(y[hit])
            return n, dep, dep * np.sqrt(hit.sum()) / np.mean(dy[hit])

        count, dep, snr = check(sel)
        nh, dh, sh = check(held)
        if count < 3:
            continue
        best.append(
            dict(
                tic=k,
                period=p,
                btjd=t0,
                hours=24 * d,
                n=count,
                ppm=dep,
                snr=snr,
                sector=int(s.max()),
                hold_n=nh,
                hold_ppm=dh,
                hold_snr=sh,
            )
        )
        if len(best) == 5:
            break
    return best


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    import pathlib

    keys = pathlib.Path("hosts.txt").read_text().split()
    out = []
    with ProcessPoolExecutor(3) as pool:
        for rows in pool.map(search, keys):
            out += rows
            write("residuals.csv", out)
            print(rows[0]["tic"], len(out), flush=True)
