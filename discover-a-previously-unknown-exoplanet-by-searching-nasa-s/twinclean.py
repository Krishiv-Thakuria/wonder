"""Evaluate the stellar clocks in training data and mask their eclipses."""

from compact109 import np, read, write, base, Path, sector, load, collect
from cmclean import mad, median_filter, uniform_filter1d, background
from scipy.ndimage import gaussian_filter1d
import sys


def source(f):
    return read(Path(f) if Path(f).exists() else base / f)


def systems():
    for row in source("twinlist.csv"):
        yield {
            k: v if k in ("tic", "train", "test") else float(v) for k, v in row.items()
        }


def raw(row, mode):
    obs = []
    for name in row[mode].split():
        sha, n = collect(name, local_only=True)
        if n >= 3000:
            t, y = load(name)
            obs.append((sector(name), t, y))
    return obs


def centered(u):
    return u - np.rint(u)


def eclipses(row, obs):
    """Photocenter near each of two deep minima, from folded training sectors only."""
    p = row["p"]
    e = row["e"]
    accum = []
    for s, t, y in obs:
        x = (t - e) / p
        j = np.floor(500 * x + 0.5).astype(int) % 500
        order = np.argsort(j)
        a = np.searchsorted(j[order], np.arange(501))
        curve = np.array(
            [
                np.median(y[order[i:h], 1]) if h > i else np.nan
                for i, h in zip(a[:-1], a[1:])
            ]
        )
        k = np.arange(500)
        use = np.isfinite(curve)
        smooth = gaussian_filter1d(
            np.interp(k, k[use], curve[use], period=500), 1.6, mode="wrap"
        )
        for star in (0, 1):
            dt = centered(k / 500.0 - star * 0.5)
            side = (abs(dt) > 0.085) & (abs(dt) < 0.15)
            local = abs(dt) < 0.07
            depth = np.median(smooth[side]) - smooth
            peak = depth[local].max()
            if peak < 3000:
                continue
            w = np.maximum(0.0, depth - 0.27 * peak) ** 1.5 * local
            offset = np.average(dt, weights=w)
            core = (depth > 0.06 * peak) & local
            width = np.max(np.abs(dt[core] - offset))
            accum.append(
                dict(
                    tic=row["tic"],
                    sector=s,
                    n=np.rint(np.mean(x)),
                    star=star,
                    shift=offset,
                    depth=peak,
                    half=width,
                )
            )
    X = np.array([[1, r["star"], r["n"] + r["star"] * 0.5] for r in accum])
    Y = np.array([r["shift"] for r in accum])
    assert np.linalg.matrix_rank(X) == 3, row["tic"]
    w = np.ones(len(Y))
    for _ in range(6):
        beta = np.linalg.lstsq(X * w[:, None], Y * w, rcond=None)[0]
        res = Y - X @ beta
        w = 1 / np.maximum(1.0, abs(res) / 0.001)
    for r, d in zip(accum, res):
        r["residual_min"] = d * p * 1440
    ab = 4.2083 * (p**2 * (row["ma"] + row["mb"])) ** (1 / 3)
    ratio = row["mb"] / (row["ma"] + row["mb"])
    hw = max(
        0.014 + 0.56 * (row["ra"] + row["rb"]) / (np.pi * ab),
        np.percentile([r["half"] for r in accum], 90) + 0.014,
    )
    return dict(
        tic=row["tic"],
        pb=p * (1 + beta[2]),
        ep=e + p * beta[0],
        phase=0.5 + beta[1] / (1 + beta[2]),
        mask=hw,
        ab=ab,
        ratio=ratio,
        chord=0.4 * (row["ra"] + row["rb"]),
        maxmin=max(abs(res)) * p * 1440,
        rmsmin=np.std(res) * p * 1440,
        ref=np.mean([obs[0][1][0], obs[-1][1][-1]]),
        span=obs[-1][1][-1] - obs[0][1][0],
    ), accum


def pos(t, g):
    s = np.sin(2 * np.pi * (t - g["ep"]) / g["pb"])
    return np.array([-s * g["ratio"], s * (1 - g["ratio"])])


def clean(t, y, g):
    ph = (t - g["ep"]) / g["pb"]
    mask = (abs(centered(ph)) > g["mask"]) & (
        abs(centered(ph - g["phase"])) > g["mask"]
    )
    t, y, ph = t[mask], y[mask], ph[mask]
    sd = mad(np.diff(y, axis=0), axis=0, scale="normal") / np.sqrt(2)
    common = ((y - median_filter(y, (41, 1), mode="nearest")) / sd).min(1)
    hot = t[(common > 6) | (uniform_filter1d(np.clip(common, -4, 10), 4) > 3.1)]
    quiet = np.searchsorted(hot, t - 42 / 1440) == np.searchsorted(
        hot, t + 8 / 1440, side="right"
    )
    # Clock drift across a sector can round two adjacent exposures to
    # one lattice site. Recover the cadence index from successive spacings
    # for smoothing only. Keep the actual times for masks and transit tests.
    grid_time = t
    cad = np.rint((t - t[0]) * 720).astype(int)
    if np.any(np.diff(cad) <= 0):
        spacing = np.rint(np.diff(t) * 720).astype(int)
        assert np.all(spacing >= 1)
        grid_time = np.r_[0, np.cumsum(spacing)] / 720
    ok = quiet.copy()
    for i in range(3):
        sky, q = background(grid_time, y, ok, 0.16)
        z = y - sky
        ok = quiet & q & (abs(z / sd) < 4).all(1)
    ok = quiet & q
    z, t, ph = z[ok], t[ok], ph[ok]
    nb = 192
    j = np.rint(ph * nb).astype(int) % nb
    bins = np.arange(nb)
    n = np.bincount(j, minlength=nb)
    w = np.minimum(60, n) * (n >= 8)
    mu = np.zeros((nb, 2))
    for i in bins[w > 0]:
        mu[i] = np.median(z[j == i], axis=0)

    def blur(x):
        return gaussian_filter1d(x, 1.7, mode="wrap", axis=0)

    curve = blur(w[:, None] * mu) / np.maximum(1e-6, blur(w)[:, None])
    z -= np.column_stack([np.interp(ph * nb % nb, bins, k, period=nb) for k in curve.T])
    sd = mad(z, axis=0, scale="normal")
    return t, z, sd


def prepare(row, g, obs, plant=None):
    out = []
    stats = []
    for s, t, y in obs:
        if plant is not None:
            y = y - plant(t)[:, None]
        u, z, sd = clean(t, y, g)
        if len(u) < 1500:
            continue
        out.append((s, u, z, sd))
        stats.append(
            dict(
                tic=row["tic"], sector=s, raw=len(t), kept=len(u), pdc=sd[0], sap=sd[1]
            )
        )
    return out, stats


if __name__ == "__main__":
    allstars = []
    alltimes = []
    for row in systems():
        try:
            obs = raw(row, "train")
        except AssertionError:
            if "--preview" in sys.argv:
                continue
            raise
        g, times = eclipses(row, obs)
        a, stats = prepare(row, g, obs)
        allstars.append(g)
        alltimes.extend(times)
        print(
            row["tic"],
            len(a),
            round(g["pb"], 7),
            round(g["phase"], 5),
            round(g["mask"], 4),
            round(g["maxmin"], 1),
            round(g["rmsmin"], 1),
            int(np.median([r["sap"] for r in stats])),
            flush=True,
        )
    if "--preview" not in sys.argv:
        write("twinstars.csv", allstars)
        write("twineclipses.csv", alltimes)
