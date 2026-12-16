"""Test for a CM Dra dip during primary eclipse, outside the trajectory windows."""

from cmjointcheck import np, source, write, ep, pb, e, p, load, array, statekeys
from cmnext import fits
from cmshape import physical, re, rad
from cmlong import profile
from compact109 import collect, cache
from scipy.interpolate import make_lsq_spline
import sys

mid = ep + round((e - 11 * p - ep) / pb) * pb
grid = np.arange(-64, 41, 2, dtype=float)
names = ["plane_sap6", "tilt_sap6", "radial_sap6", "original", "flex_sap6"]


def curves(show):
    cache.mkdir(exist_ok=True)
    windows = []
    idx = []
    for row in source("cmdra_files.csv"):
        s = int(row["sector"])
        tag = row["name"]
        sha, n = collect(tag)
        idx.append(dict(sector=s, name=tag, sha=sha, n=n))
        t, y = load(tag)
        if not n:
            continue
        k = np.rint((t - mid) / pb).astype(int)
        dt = (t - mid - k * pb) * 1440
        for j in np.unique(k):
            if j == 0 and not show:
                continue
            ok = (k == j) & (dt >= -67) & (dt <= 42.98)
            x = dt[ok]
            if (
                len(x) < 52
                or x.min() > grid[0]
                or x.max() < grid[-1]
                or np.diff(x).max() > 2.1
            ):
                continue
            z = y[ok]
            assert np.isfinite(z).all()
            z = z - np.median(z[x < -46], axis=0)
            windows.append((s, j, x, z))
    if show:
        assert sum(j == 0 for s, j, x, z in windows) == 1
    return windows, idx


def average(w, col):
    # Robust cubic spline from the odd sectors. No even sector used.
    x = np.concatenate([a for _, _, a, b in w])
    y = np.concatenate([b[:, col] for _, _, a, b in w])
    ii = np.argsort(x)
    x, y = x[ii], y[ii]
    knots = np.r_[[-67.1] * 4, np.arange(-66, 42.1, 0.75), [43.1] * 4]
    weight = np.ones(len(x))
    for i in range(5):
        f = make_lsq_spline(x, y, knots, w=np.sqrt(weight))
        weight = np.minimum(1, 4500 / np.maximum(abs(y - f(x)), 1))
    return f


def residual(w, col, f):
    return np.array([np.interp(grid, x, y[:, col] - f(x)) for s, j, x, y in w])


def weights(a, f, drift=True):
    # Equal weight to dates with modest residuals. Bound the influence of a flare.
    mu = np.median(a, axis=0)
    z = a - mu
    z = z / np.maximum(1, np.sqrt((z**2).mean(1)) / 6000)[:, None]
    C = z.T @ z / len(z) + np.eye(len(grid)) * 850**2
    X = [np.ones(len(grid)), grid / 60, f(grid) / 5e5]
    if drift:
        X.append(f(grid, 1) / 2e4)
    B = np.column_stack(X)
    inv = np.linalg.inv(C)
    Q = inv - inv @ B @ np.linalg.inv(B.T @ inv @ B) @ B.T @ inv
    return mu, Q


def signal(row, w):
    v = np.arange(-69, 70, 0.05)
    t = mid + v / 1440
    both = physical(t, array(row, statekeys), 0.025)
    occ = both[0] < (1 + float(row["earth"]) * re / rad[0])
    edge = both[1, occ].min()
    assert (
        edge > 1.1
    )  # The overlapping disks of the stars never intersect the planet here.
    m = profile(t, 2.0, row)
    basis = np.array([np.interp(grid, x, np.interp(x, v, m)) for s, j, x, y in w])
    return basis, dict(start=v[occ].min(), end=v[occ].max(), other=edge, peak=m.max())


def run(show=False):
    windows, idx = curves(show)
    train = [r for r in windows if r[0] % 2]
    hold = [r for r in windows if not r[0] % 2]
    centers = np.array([r[1] for r in hold])
    controls = centers != 0
    print("train", len(train), "controls", controls.sum(), "show", show)
    if show:
        assert (~controls).sum() == 1
    score = []
    table = []
    series = []
    geom = {}
    for name, r in fits():
        if name in names:
            geom[name] = signal(r, hold)
    for col, key in [(1, "sap"), (0, "pdc")]:
        f = average(train, col)
        train_y = residual(train, col, f)
        Y = residual(hold, col, f)
        for drift in [True, False]:
            mu, Q = weights(train_y, f, drift)
            for name in names:
                L, meta = geom[name]
                R = L @ Q
                k = (L * R).sum(1)
                a = -(R * (Y - mu)).sum(1) / k
                # A synthetic source losing L raises the matched amplitude by exactly one.
                ai = -(R * (Y - mu - L)).sum(1) / k
                assert max(abs(ai - a - 1)) < 1.0e-6
                v = a[controls]
                cut = np.quantile(v, 0.95)
                noise = np.median(abs(v - np.median(v))) * 1.4826
                cfg = dict(model=name, col=key, drift=int(drift))
                stats = dict(
                    **cfg,
                    **meta,
                    train=len(train),
                    control=len(v),
                    center=np.median(v),
                    noise=noise,
                    cut=cut,
                    power=np.mean(ai[controls] > cut),
                )
                if show:
                    j = np.flatnonzero(~controls)[0]
                    stats.update(
                        a=a[j], rank=1 + sum(v >= a[j]), z=(a[j] - np.median(v)) / noise
                    )
                    for i, (s, n, x, y) in enumerate(hold):
                        score.append(dict(**cfg, sector=s, shift=n, amp=a[i]))
                    B = R[j] / k[j]
                    if drift and name in ("plane_sap6", "tilt_sap6"):
                        for i, u in enumerate(grid):
                            series.append(
                                dict(
                                    **cfg,
                                    minute=u,
                                    pred=L[j, i],
                                    resid=Y[j, i] - mu[i],
                                    weight=B[i],
                                )
                            )
                table.append(stats)
                if key == "sap" and drift:
                    print(
                        name,
                        *[
                            round(float(stats[k]), 3)
                            for k in (
                                "start",
                                "other",
                                "noise",
                                "cut",
                                "power",
                                "a",
                                "rank",
                                "z",
                            )
                            if k in stats
                        ],
                    )
    if show:
        write("cmrisescores.csv", score)
        write("cmrisepoints.csv", series)
        write("cmrise.csv", table)
    else:
        write("cmriseindex.csv", idx)
        write("cmriseplan.csv", table)


if __name__ == "__main__":
    run("--test" in sys.argv)
