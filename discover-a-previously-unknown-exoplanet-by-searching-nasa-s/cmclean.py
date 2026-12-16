"""CM Dra, fixed near-circular stellar tracks and a sliding, gap-aware baseline."""

from scipy.stats import median_abs_deviation as mad
from scipy.signal import fftconvolve
from scipy.ndimage import median_filter, uniform_filter1d
from cmdra import np, load, plan, collect, read, write, base, Path

# CM Dra parameters from table 4 of arXiv:2507.17035. Adopted primary
# midtime from the first TESS measurements. Ignore small eccentricity for tracks.
pb = 1.268390011
ep = 1738.66065
ab = 3.7612
rad = np.array([0.2638, 0.2458])
mass = np.array([0.2307, 0.2136])
ratio = mass[::-1] / mass.sum()
ref = 2325.0
re = 0.009158
pi = np.pi


def pos(t):
    s = np.sin(2 * pi * (t - ep) / pb)
    return np.array([-ratio[0] * s, ratio[1] * s])


def model(t, p, e, way=1, impact=0.0):
    # Instantaneous, circular, edge-on projected overlap in the small-disk limit.
    phase = 2 * pi * (t - e) / p
    ap = (p / pb) ** (2 / 3) * ab
    x = ap * np.sin(phase)
    out = []
    for z, r, light in zip(pos(t), rad, (0.545, 0.455)):
        d = np.hypot(x - way * z * ab, impact * rad[0]) / r
        mu = np.sqrt(np.maximum(0, 1 - d * d))
        out.append(
            (np.cos(phase) > 0)
            * (d < 1)
            * light
            * (re / r) ** 2
            * (0.55 + 0.45 * mu)
            / 0.85
            * 1.0e6
        )
    return np.array(out)


def background(t, y, ok, width):
    # Gaussian local linear fit on the two-minute lattice.
    j = np.rint((t - t[0]) * 720).astype(int)
    assert np.all(np.diff(j) > 0)
    n = j[-1] + 1
    w = int(round(3.5 * width * 720))
    x = np.arange(-w, w + 1) / (width * 720)
    g = np.exp(-x * x / 2)
    g /= sum(g)
    a = np.zeros((n, 1 + y.shape[1]))
    a[j[ok]] = np.column_stack([np.ones(ok.sum()), y[ok]])

    def smooth(k):
        return fftconvolve(a, k[:, None], axes=0, mode="same")[j]

    p = smooth(g)
    b = smooth(x * g)
    c = fftconvolve(a[:, 0], x * x * g, mode="same")[j]
    m = p[:, 0] * c - b[:, 0] ** 2
    trend = (p[:, 1:] * c[:, None] - b[:, 1:] * b[:, :1]) / np.maximum(
        m[:, None], 1.0e-7
    )
    return trend, (p[:, 0] > 0.36) & (m > 0.060)


def clean(t, y, width=0.156):
    mask = abs((t - ep + pb * 0.25) % (pb / 2) - pb * 0.25) > 0.051
    y, t = y[mask], t[mask]
    sig = mad(np.diff(y, axis=0), axis=0, scale="normal") / np.sqrt(2)
    high = (y - median_filter(y, (41, 1), mode="nearest")) / sig
    common = high.min(1)
    up = t[(common > 6.0) | (uniform_filter1d(np.clip(common, -4, 10), 4) > 3.1)]
    quiet = np.searchsorted(up, t - 42 / 1440) == np.searchsorted(
        up, t + 8 / 1440, side="right"
    )
    good = quiet.copy()
    for _ in range(3):
        sky, q = background(t, y, good, width)
        res = y - sky
        good = quiet & q & (abs(res / sig) < 4).all(1)
    good = quiet & q
    noise = mad(res[good], axis=0, scale="normal")
    return t[good], res[good], noise, len(t), len(up)


def fetch(mode, width=0.156, plant=None):
    a = []
    rows = []
    meta = "cmdra_" + mode + ".csv"
    tab = read(Path(meta) if Path(meta).exists() else base / meta)
    for r in tab:
        f = r["name"]
        assert r["set"] == mode and collect(f, local_only=True)[0] == r["sha"]
        t, y = load(f)
        if plant is not None:
            y = y - plant(t)[:, None]
        u, z, s, n, hot = clean(t, y, width)
        a.append((int(r["sector"]), u, z, s))
        rows.append(
            dict(
                sector=r["sector"],
                first=t[0],
                last=t[-1],
                total=len(t),
                outside=n,
                high=hot,
                kept=len(u),
                pdc=s[0],
                sap=s[1],
            )
        )
    return a, rows


def phase_clean(a):
    # Estimate a separate out-of-eclipse baseline at each repeating
    # binary phase, independently within every observing sector.
    from scipy.ndimage import gaussian_filter1d

    out = []
    for s, t, y, scale in a:
        nb = 192
        r = (t - ep) * nb / pb
        j = np.rint(r).astype(int) % nb
        bins = np.arange(nb)
        c = np.bincount(j, minlength=nb)
        center = np.zeros((nb, 2))
        for i in bins[c >= 8]:
            center[i] = np.median(y[j == i], axis=0)
        w = np.minimum(60, c) * (c >= 8)

        def blur(x):
            return gaussian_filter1d(x, 1.7, mode="wrap", axis=0)

        curve = blur(w[:, None] * center) / np.maximum(1.0e-6, blur(w)[:, None])
        z = y - np.column_stack(
            [np.interp(r % nb, bins, v, period=nb) for v in curve.T]
        )
        noise = mad(z, axis=0, scale="normal")
        out.append((s, t, z, noise))
    return out
