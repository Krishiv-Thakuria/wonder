"""Search for periodic reflex delays after fitting fixed timing nuisances on each date subset."""

from collections import defaultdict

import numpy as np

from beatlist import read
from beatlist import write as write
from legorbit import bank as bank
from legorbit import orth, project

year = 365.25


def records(f):
    result = defaultdict(list)
    for r in read(f):
        result[r["name"]].append(r)
    return result


def mass_scale(period, delay, m=1.4):
    """Circular light-travel delay in microseconds to minimum masses, Earth units."""
    from astropy.constants import GM_earth, GM_sun, c

    a = (m * GM_sun.value * (period * 86400 / (2 * np.pi)) ** 2) ** (1 / 3)
    return delay * 1e-6 * c.value / a * m * GM_sun.value / GM_earth.value


def series(rows):
    return np.array(
        [[float(v[k]) for k in ["t", "mhz", "delay", "whitened", "err"]] for v in rows]
    ).T


def baseline(t, freq, pb):
    x = (t - t.mean()) / np.ptp(t)
    terms = [np.ones(len(t)), x, x * x]
    bands = np.digitize(freq, [600, 1000, 1800])
    for k in np.unique(bands)[1:]:
        terms.append((bands == k) * 1.0)
    dispersive = (1000 / freq) ** 2
    terms.extend([dispersive, x * dispersive])
    for j in (1, 2):
        phase = 2 * np.pi * j * t / year
        for trig in (np.cos, np.sin):
            terms.append(trig(phase))
            if j == 1:
                terms.append(x * trig(phase))
    if pb > 0:
        for j in (1, 2):
            phase = 2 * np.pi * j * t / pb
            terms.extend([np.cos(phase), np.sin(phase)])
    return np.column_stack(terms)


def model(rows, info):
    t, f, y, z, err = series(rows)
    x = baseline(t, f, float(info["period"]))
    w0 = 1 / np.hypot(err, 0.5 * np.median(err))
    # Control the total influence of densely repeated radio observations on one date.
    _, inv = np.unique(np.floor(t + 0.5), return_inverse=True)
    counts = np.bincount(inv)
    w0 = w0 / np.sqrt(counts[inv])
    w = w0.copy()
    for _ in range(3):
        q = orth(w[:, None] * x)
        u = project(w * z, q) * w0 / w
        scale = max(1.0, 1.4826 * np.median(abs(u - np.median(u))))
        w = w0 * np.minimum(1.0, 4.5 * scale / np.maximum(abs(u), 1e-12))
    q = orth(w[:, None] * x)
    return (t, w, q, project(w * z, q), f), project(w * y, q)


def wave(t, f, a, b):
    phase = t * (2 * np.pi * f)
    return np.cos(phase) * a + np.sin(phase) * b


def permitted(freq, info):
    f = np.asarray(freq)
    span = float(info["early_span"])
    maximum = min(650, span / 5, float(info["late_span"]) / 2)
    ok = (f >= 1 / maximum) & (f <= 1 / 22)
    for j in (1, 2):
        ok &= abs(f - j / year) > 1.25 / span
    pb = float(info["period"])
    if pb > 0:
        ok &= (f <= 1 / (3.5 * pb)) | (f >= 1 / (0.15 * pb))
    return ok


def candidates(info):
    return (
        int(info["early_days"]) >= 55
        and int(info["late_days"]) >= 24
        and float(info["early_span"]) >= 720
    )
