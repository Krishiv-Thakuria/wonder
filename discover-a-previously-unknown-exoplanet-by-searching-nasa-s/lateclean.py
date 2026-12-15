"""Mask rapid stellar brightenings and fit strong spectral lines before a transit search."""

import time
from contextlib import contextmanager
from unittest.mock import patch

from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.optimize import minimize_scalar
from scipy.stats import median_abs_deviation as mad

import latefit as lf
import lateprofile as lp
from latechoose import choose, merit
from lateprofile import np, read, sector, write

pilot = ["170699229", "121158260", "80290366", "170673573"]


def mask(t, y):
    # A flare is a rapid positive excursion in both light curves.
    # Estimate the two-minute noise using first differences.
    high = y - median_filter(y, (71, 1), mode="nearest")
    s = mad(np.diff(y, axis=0), axis=0, scale="normal") / np.sqrt(2)
    common = (high / s).min(1)
    up = (common > 6) | (uniform_filter1d(common, 5) > 3.5)
    loc = t[up]
    # Drop samples from four minutes before to 36 minutes after each excursion.
    return np.searchsorted(loc, t - 36 / 1440) == np.searchsorted(
        loc, t + 4 / 1440, side="right"
    )


def clean(t, y, hot=False, waves=True, flares=True):
    good = mask(t, y) if flares and not hot else np.ones(len(t), bool)
    x = t[good] - np.mean(t)
    z = y[good].copy()
    work = z[:, 0].copy()
    sig = mad(work, scale="normal")
    work = np.clip(work, np.median(work) - 5 * sig, np.median(work) + 5 * sig)
    init = work.var()
    freq = []
    if waves:
        for j in range(16):
            ls = LombScargle(x, work)
            f, ps = ls.autopower(
                minimum_frequency=0.45,
                maximum_frequency=96 if hot else 16,
                samples_per_peak=5,
                method="fast",
            )
            i = np.argmax(ps)
            if ps[i] * work.var() < 0.004 * init:
                break
            df = f[1] - f[0]
            a = minimize_scalar(
                lambda a, ls=ls: -ls.power(a, method="cython"),
                bounds=(f[i] - df, f[i] + df),
                method="bounded",
            ).x
            freq.append(float(a))
            angle = 2 * np.pi * x * a
            X = np.column_stack([np.sin(angle), np.cos(angle), np.ones_like(x)])
            # Exclude isolated outliers when estimating amplitudes. Only subtract the oscillation.
            ok = abs(work - np.median(work)) < 4 * mad(work, scale="normal")
            beta = np.linalg.lstsq(X[ok], np.column_stack([work, z])[ok], rcond=None)[0]
            pred = X[:, :2] @ beta[:2]
            work -= pred[:, 0]
            z -= pred[:, 1:]
    return (t[good], z), {
        "n": len(t),
        "masked": len(t) - len(x),
        "modes": len(freq),
        "strongest": freq[0] if freq else 0,
        "removed": 1 - work.var() / init,
    }


@contextmanager
def prepared(v, files, inj=None, waves=True, flares=True):
    tab = {}
    logs = []
    for name in files:
        t, y = lp.prepare(name, inj)
        a, s = clean(t, y, v["sample"] == "hot", waves, flares)
        tab[name] = a
        logs.append(dict(tic=v["tic"], sector=sector(name), **s))

    def use(name, injection=None):
        assert injection is None
        return tab[name]

    with patch.object(lp, "prepare", use), patch.object(lf, "prepare", use):
        yield logs


def fake(v, scale, waves, flares):
    p, e, d, h = lp.inject(v)
    inj = (p, e, d, h * scale)
    with prepared(v, v["search"].split(), inj, waves, flares):
        bank = lp.scan(v)[:10]
    hits = [
        r
        for r in bank
        if abs((r["epoch"] - e + p / 2) % p - p / 2) < 0.5 * d
        and abs(r["p"] / p - 1) * r["span"] < d
    ]
    return {
        "tic": v["tic"],
        "p": p,
        "width": d,
        "ppm": h * scale,
        "waves": int(waves),
        "flares": int(flares),
        "rank": hits[0]["rank"] if hits else 0,
        "score": hits[0]["score"] if hits else 0,
        "top": bank[0]["p"],
        "best": bank[0]["score"],
    }


def actual(v):
    with prepared(v, v["search"].split()) as logs:
        best, events = lf.measure(v)
    return choose(best), logs, events


def demo():
    sample = read("latestars.csv")
    old = read("latechosen.csv")
    out = []
    cleaned = []
    logs = []
    preds = []
    for tic in pilot:
        v = next(r for r in sample if r["tic"] == tic)
        t0 = time.monotonic()
        rows, info, _ = actual(v)
        logs += info
        preds += rows
        for sign in [1, -1]:
            u = max(
                (r for r in old if r["tic"] == tic and int(r["sign"]) == sign),
                key=merit,
            )
            r = max((r for r in rows if r["sign"] == sign), key=merit)
            cleaned.append(
                {
                    "tic": tic,
                    "sign": sign,
                    "old_period": u["new_p"],
                    "old": merit(u),
                    "new_period": r["new_p"],
                    "new": merit(r),
                }
            )
            print(
                tic,
                sign,
                round(merit(u), 2),
                round(merit(r), 2),
                round(r["new_p"], 6),
                flush=True,
            )
        for scale in [1, 0.5]:
            for a, b in [(False, False), (True, True)] + (
                [(False, True), (True, False)] if tic == pilot[0] else []
            ):
                q = fake(v, scale, a, b)
                out.append(q)
                print(
                    scale,
                    int(a),
                    int(b),
                    q["rank"],
                    round(q["score"], 2),
                    round(q["top"], 5),
                    flush=True,
                )
        print("seconds", round(time.monotonic() - t0, 2), flush=True)
    for name, items in [
        ("fake", out),
        ("best", cleaned),
        ("log", logs),
        ("new", preds),
    ]:
        write("lateclean_" + name + ".csv", items)


if __name__ == "__main__":
    demo()
