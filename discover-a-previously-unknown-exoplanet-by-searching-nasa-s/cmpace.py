"""Diagnose CM Dra crossing times by adjusting the planet's clock, leaving the stars alone."""

from cmshape import (
    np,
    source,
    write,
    e,
    p,
    ab,
    rad,
    re,
    pair,
    inc,
    ratio,
    sky,
    array,
    statekeys,
    occult,
    loss,
)
from cmwindow import ep, pb, series, load
from cmlong import reference
from scipy.stats import median_abs_deviation as mad


def grid(r, t, c, sub, dt, rate):
    # Truncate angular quadrature error with a finely sampled static profile.
    u = c + np.arange(-1600, 1601) / 1440
    X, Y, Z = sky(u, array(r, statekeys)).T
    cross = np.interp(0, X, u)
    assert X.min() < 0 < X.max() and np.all(np.diff(X) > 0) and Z.min() > 0
    v = t.reshape(-1)
    x, z = pair(v)
    a = ab * x
    b = ab * z * np.cos(inc)
    sep = np.arange(12001) / 1e4
    profiles = [
        1e6 * L * occult(sep, float(r["earth"]) * re / rad[j], 0.45, 0.0)
        for j, L in enumerate([0.545, 0.455])
    ]
    for i in range(0, len(dt), 48):
        d = dt[i : i + 48, None]
        speed = rate[i : i + 48, None]
        tau = cross + speed * (v - cross - d / 1440)
        assert tau.min() > u[0] and tau.max() < u[-1]
        xx = np.interp(tau, u, X)
        yy = np.interp(tau, u, Y)
        m = np.zeros_like(tau)
        for j in [0, 1]:
            k = (1 - 2 * j) * ratio[j]
            gap = np.hypot(xx + k * a, yy + k * b) / rad[j]
            m += np.interp(gap, sep, profiles[j])
        yield m.reshape((len(d), -1, sub)).mean(2)


def score(x, y, sig):
    # Vectorized separate robust line fit for each timing hypothesis.
    w = np.ones_like(y)
    for i in range(5):
        C = w.sum(1)
        U = w @ x
        V = w @ (x * x)
        Z = (w * y).sum(1)
        F = (w * y) @ x
        det = C * V - U * U
        res = (
            y - ((V * Z - U * F)[:, None] + (C * F - U * Z)[:, None] * x) / det[:, None]
        ) / sig
        w = 1 / np.sqrt(1 + (res / 1.8) ** 2)
    return loss(res).sum(1)


def measure(s, n, lr, row, dt, rate):
    if s == 56:
        name = next(
            v["name"] for v in source("cmdra_files.csv") if int(v["sector"]) == s
        )
        t, y = load(name)
        exp = 2.0
    else:
        t, y, exp = series(s)
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    c = e + p * n
    x = (t - c) * 24
    sig = mad(np.diff(y[sep > 0.064], axis=0), scale="normal", axis=0) / np.sqrt(2)
    results = []
    for side, (l, h) in enumerate(lr):
        take = (x >= l) & (x <= h) & (sep > 0.047 + exp / 2880)
        if take.sum() < 8:
            continue
        u = t[take]
        hr = x[take]
        ref = reference(t, y, u, 6)
        if ref is None:
            ref = np.zeros_like(y[take])
        sub = 15 if s == 15 else 3
        v = u[:, None] + (np.arange(sub) + 0.5 - sub * 0.5) * exp / (sub * 1440)
        models = np.vstack(list(grid(row, v, c, sub, dt, rate)))
        for k, key in enumerate(["pdc", "sap"]):
            for w, z in [(0, y[take, k]), (6, y[take, k] - ref[:, k])]:
                z = z - np.median(z)
                q = (hr - hr.mean()) / np.ptp(hr)
                raw = score(q, z[None, :], sig[k])[0]
                gains = raw - score(q, z[None, :] + models, sig[k])
                results.append((side, key, w, gains))
    return results


def run():
    r = source("cmshape.csv")[0]
    visits = {int(v["sector"]): int(v["cycle"]) for v in source("cmwindow.csv")}
    visits[56] = 19
    d, f = np.meshgrid(np.arange(-120, 121, 3), np.arange(80, 121, 1) / 100.0)
    dt, rate = d.ravel(), f.ravel()
    data = []
    parts = []
    for s, n in sorted(visits.items()):
        lr = [(-10, -1), (1, 10)]
        if s in [24, 25]:
            lr = [(3.4, 11.7)]
        if s == 26:
            lr = [(-13, -1.5), (2.5, 11.7)]
        if s == 15:
            lr = [(-8, -1), (1, 9)]
        gains = measure(s, n, lr, r, dt, rate)
        for key in ["sap", "pdc"]:
            for w in [0, 6]:
                a = [g for i, k, ref, g in gains if k == key and ref == w]
                if not a:
                    continue
                total = sum(a)
                for mode, valid in [
                    ("fixed", (dt == 0) & (rate == 1)),
                    ("offset", rate == 1),
                    ("speed", dt == 0),
                    ("both", rate > 0),
                ]:
                    j = np.argmax(np.where(valid, total, -np.inf))
                    data.append(
                        dict(
                            sector=s,
                            cycle=n,
                            key=key,
                            ref=w,
                            mode=mode,
                            dt=dt[j],
                            rate=rate[j],
                            gain=total[j],
                            first=a[0][j],
                            second=a[1][j] if len(a) > 1 else "",
                        )
                    )
                if key == "sap" and w == 6:
                    print(
                        s,
                        *(f"{b['dt']}/{b['rate']}={b['gain']:.1f}" for b in data[-4:]),
                        flush=True,
                    )
                    if s in [15, 16, 24, 25, 26]:
                        parts.extend(
                            [
                                dict(sector=s, dt=dt[j], rate=rate[j], gain=total[j])
                                for j in range(len(dt))
                            ]
                        )
    write("cmpace.csv", data)
    write("cmpace_maps.csv", parts)


if __name__ == "__main__":
    run()
