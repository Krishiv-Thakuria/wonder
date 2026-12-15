"""Project the Parkes arrivals and the independent 26-day forecast onto the same timing residual space."""

from pathlib import Path

import numpy as np

from beatlist import read, write
from legorbit import project
from pulsemodel import wave

base = Path(__file__).parent


def prediction():
    return next(
        x
        for x in read(base / "pulsepred.csv")
        if x["name"] == "J1909-3744" and x["rank"] == "1"
    )


def visits(cache, correction):
    t, f, y, s, x = [cache[k] for k in ("t", "f", "y", "sig", "X")]
    r = prediction()
    c, d = float(r["cos"]), float(r["sin"])
    expected = wave(t - 56000, 1 / float(r["period"]), c, d)
    assert len(y) == 9644
    x = x / s[:, None]
    x = x / np.linalg.norm(x, axis=0)
    q, sv, _ = np.linalg.svd(x, full_matrices=False)
    q = q[:, sv > sv.max() * 1.0e-12]
    assert q.shape == (9644, 50)
    yy = project(np.column_stack([y, y + correction, expected]) / s[:, None], q)
    wrms = np.sqrt(np.sum(yy**2, axis=0) / np.sum(s**-2))
    print("projected WRMS (us)", wrms)
    print("chi / df", np.sum(yy[:, 1] ** 2) / (len(y) - 50))
    assert wrms[1] < 0.36
    v = yy * s[:, None]
    from parkdispersion import daily

    daily(t, s, f, v[:, 1], v[:, 2])
    tags = []
    for line, g, now in zip(Path("parkes.tim").read_text().splitlines()[2:], f, t):
        a = line.split()
        assert abs(float(a[1]) - g) < 1.0e-6 and abs(float(a[2]) - now) < 1.0e-5
        tags.append(a[a.index("-f") + 1])
    visits = []
    for name in sorted(set(tags)):
        ii = np.flatnonzero(np.array(tags) == name)
        ii = ii[np.argsort(t[ii])]
        span = [0]
        for i in range(1, len(ii)):
            if t[ii[i]] - t[ii[span[-1]]] > 1 / 24:
                span.append(i)
        for j in np.split(ii, span[1:]):
            w = s[j] ** -2
            time, freq, simple, fine, pred, before = np.average(
                np.column_stack((t[j], f[j], v[j], expected[j])), axis=0, weights=w
            )
            visits.append(
                dict(
                    name=name,
                    n=len(j),
                    t=time - 56000,
                    mhz=freq,
                    delay=fine,
                    whitened=fine,
                    err=w.sum() ** -0.5,
                    forecast=pred,
                    unprojected=before,
                    standard=simple,
                )
            )
    visits.sort(key=lambda x: x["t"])
    assert sum(r["n"] for r in visits) == 9644
    write("parkvisits.csv", visits)
    print(len(visits), "visits")
