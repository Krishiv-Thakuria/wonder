"""Estimate depths at native cadence. No interpolated telescope samples."""

from compact109 import load, np, sector
from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation
import subprocess

D = np.array(
    [0.021, 0.028, 0.038, 0.051, 0.068, 0.09, 0.12, 0.16, 0.212, 0.28, 0.37, 0.49]
)
tick = 1 / 144


def fits(t, y, times, widths=D):
    assert (
        y.shape == (len(t), 2)
        and len(t) > 0
        and np.all(np.diff(t) > 0)
        and np.all(np.diff(times) > 0)
    )
    body = f"{len(t)} {len(widths)} {len(times)}|".encode()
    for a in [np.column_stack((t, y)), widths, times]:
        body += np.asarray(a, "f8").tobytes()
    r = subprocess.check_output(["./planeshape"], input=body)
    return np.frombuffer(r, dtype="f8").reshape((len(widths), len(times), 6))


def masks(v):
    return [tuple(map(float, z.split(","))) for z in v["masks"].split("|")]


def clean(v, f, ignore=None, add=None):
    t, y = load(f)
    if len(t) < 800:
        return
    good = np.ones(len(t), bool)
    for p, e, h in masks(v):
        if ignore is not None and abs(p / ignore - 1) < 0.002:
            continue
        good &= abs((t - e + p / 2) % p - p / 2) > min(
            0.2 * p, max(1.05 * h / 24, 0.05)
        )
    t, y = t[good], y[good]
    if len(t) < 800:
        return
    if add is not None:
        p, e, d, depth = add
        u = abs((t - e + p / 2) % p - p / 2) / d
        y -= depth * np.clip((0.5 - u) / 0.18, 0, 1)[:, None]
    # Flag impulsive points in both series. Use short local differences so a
    # long smooth depression is not by itself treated as an impulse.
    diff = y - median_filter(y, size=(11, 1), mode="nearest")
    scale = median_abs_deviation(diff, axis=0, scale="normal")
    if min(scale) <= 0:
        return
    ok = (abs(diff) < 10 * scale).all(1)
    if sum(ok) < 800:
        return
    return t[ok], y[ok]


def norm(f):
    a = np.zeros(f.shape[:2] + (4,), dtype="f4")
    for j in range(len(f)):
        ok = f[j, :, 4] > 0
        if sum(ok) < 80:
            continue
        scores = f[j, ok, :4] * np.sqrt(f[j, ok, 4:]).repeat(2, axis=1)
        u = np.median(scores, axis=0)
        s = median_abs_deviation(scores, axis=0, scale="normal")
        if min(s) <= 0:
            continue
        a[j, ok] = np.clip((scores - u) / s, -4.5, 4.5)
    return a


def profile(v, name, ignore=None, add=None):
    result = clean(v, name, ignore, add)
    if result is None:
        return
    t, y = result
    pix = np.arange(int(np.ceil(t[0] * 144)), int(t[-1] * 144) + 1)
    times = pix * tick
    f = fits(t, y, times)
    z = norm(f)
    return sector(name), pix, z, f


def test():
    rng = np.random.default_rng(240710)
    u = np.arange(0, 6, 1 / 720)
    t = u[rng.random(len(u)) > 0.15] + 1400
    y = rng.standard_normal((len(t), 2)) * 75
    y += np.column_stack((10 * (t - 1403) ** 2, 15 * (t - 1403)))
    times = 1401 + np.arange(200) / 100
    f = fits(t, y, times)
    checked = 0
    for j, d in enumerate(D):
        for i in range(len(times)):
            s = f[j, i]
            if s[4] == 0:
                continue
            u = (t - times[i]) / d
            ok = (t >= times[i] - 2.45 * d) & (t <= times[i] + 2.45 * d)
            x = u[ok]
            T = -np.clip((0.5 - abs(x)) / 0.18, 0, 1)
            for k, order in enumerate([2, 1]):
                a = np.column_stack([x**l for l in range(order + 1)] + [T])
                est = np.linalg.lstsq(a, y[ok], rcond=None)[0][-1]
                val = 1 / np.linalg.inv(a.T @ a)[-1, -1]
                assert abs(val - s[4 + k]) < 1e-6 and np.allclose(
                    est, s[2 * k : 2 * k + 2], rtol=0, atol=1e-7
                )
                checked += 1
    print("irregular-window fit checks", checked)
    # Check exact recovery in the presence of a quadratic trend, without noise.
    d = 0.12
    x = t - 1402
    y = (11 + 42 * x - 13 * x * x - 185 * np.clip((0.5 - abs(x) / d) / 0.18, 0, 1))[
        :, None
    ] * np.array([1, 1.5])
    assert np.allclose(fits(t, y, [1402], [d])[0, 0, :2], [185, 277.5])


if __name__ == "__main__":
    test()
