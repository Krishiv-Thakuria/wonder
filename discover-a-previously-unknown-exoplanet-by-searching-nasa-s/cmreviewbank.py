"""Standalone replay of the 216 comparisons using the original cleaning and scoring functions."""

from cmreview import read as source, Path, csv, np, mad, hashlib
from cmquick import FILES, fetch as get_sap
from scipy.signal import fftconvolve
from scipy.ndimage import median_filter, uniform_filter1d
from astropy.io import fits
from io import BytesIO

bins = 16384
chord = 0.210
pb = 1.268390011
ep = 1738.66065
ab = 3.7612
mass = np.array([0.2307, 0.2136])
ratio = mass[::-1] / mass.sum()
pi = np.pi


def write(name, rows):
    with open(name, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def sector(name):
    return int(name.split("-")[1][1:])


def fetch(mode):
    assert mode == "test"
    a = []
    for s, (name, digest) in FILES.items():
        if s == 56:
            continue
        get_sap(s)
        b = Path(name).read_bytes()
        assert hashlib.sha256(b).hexdigest() == digest
        arr = unpack(name, b)
        u, z, noise, _, _ = clean(arr[:, 0], arr[:, 1:].astype("f4").astype(float))
        a.append((s, u, z, noise))
    return a, []


def unpack(name, b):
    with fits.open(BytesIO(b), memmap=False) as hd:
        h = hd[0].header
        assert int(name.split("-")[2]) == h["TICID"] and sector(name) == h["SECTOR"]
        a = hd[1].data
        good = a["QUALITY"] == 0
        t = a["TIME"].astype(float)
        y = np.column_stack([a[k].astype(float) for k in ("PDCSAP_FLUX", "SAP_FLUX")])
        good &= np.isfinite(t) & np.isfinite(y).all(1)
        t, y = t[good], y[good]
        if len(t) < 800:
            return np.empty((0, 3))
        assert (np.diff(t) > 0).all()
        y = (y / np.median(y, axis=0) - 1) * 1e6
        # Keep cadences at native resolution. The relative time is float64.
        return np.column_stack((t, y))


def pos(t):
    s = np.sin(2 * pi * (t - ep) / pb)
    return np.array([-ratio[0] * s, ratio[1] * s])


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


def weighted(z, sig):
    z = -np.clip(z / sig, -4, 4)
    return np.column_stack(
        [z / (sig.mean() / 1000), np.full(len(z), 1 / (sig.mean() / 1000) ** 2)]
    )


def shifts(t, z, sig, p, e, way):
    # Each two-minute sample covers a short interval of possible epochs for
    # each projected stellar disk. Difference arrays accumulate every phase.
    w = weighted(z, sig)
    out = np.zeros((3, bins))
    r = (t - e) / p
    ap = ab * (p / pb) ** (2 / 3)
    for x in pos(t) * way * ab if way else np.zeros((1, len(t))):
        l = (
            np.ceil((r - np.arcsin((x + chord) / ap) / (2 * pi)) * bins).astype(int)
            % bins
        )
        h = (
            np.ceil((r - np.arcsin((x - chord) / ap) / (2 * pi)) * bins).astype(int)
            % bins
        )
        for i, u in enumerate(w.T):
            diff = np.bincount(l, u, minlength=bins) - np.bincount(h, u, minlength=bins)
            out[i] += diff.cumsum() + u[l > h].sum()
    out[:, out[2] < 1.0e-6] = 0
    return out


def windows(t, p, e, way):
    a = ab * (p / pb) ** (2 / 3)
    x = 2 * pi * (t - e) / p
    for u in pos(t) * way * ab if way else np.zeros((1, len(t))):
        yield (np.cos(x) > 0) & (abs(a * np.sin(x) - u) < chord)


def stats(a, sign):
    b = a.sum(0)
    u = sign * b[:2] / np.sqrt(np.maximum(1.0e-8, b[2]))
    omit = sign * (b[:2] - a[:, :2]) / np.sqrt(np.maximum(1.0e-8, b[2] - a[:, 2:3]))
    leave = omit.min((0, 1))
    n = (a[:, 2] > 1.0).sum(0)
    stat = np.where(n >= 4, np.minimum(np.min(u, axis=0), leave + 1.4), -1.0e5)
    return stat, leave, u, n
