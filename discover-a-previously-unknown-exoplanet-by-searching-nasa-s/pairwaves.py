"""Fit gamma Doradus pulsations with the 41.64-day windows masked."""

from paircheck import np, param, raw, systems, write, sys
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar


def getdata():
    tic = "377190161"
    stars, pred, _ = param(1)
    g = stars[tic]
    r = next(
        r
        for r in pred
        if r["tic"] == tic
        and r["kind"] == "fixed"
        and r["sign"] == "1"
        and r["rank"] == "7"
    )
    v = next(v for v in systems(1) if v["tic"] == tic)
    p, e, pb = float(r["p"]), float(r["e"]), g["pb"]
    width = p * np.arcsin(g["chord"] / g["ab"] * (p / pb) ** (-2 / 3)) / (2 * np.pi)
    data = []
    for mode in ["train", "test"]:
        for sector, t, y in raw(v, mode):
            ph = ((t - g["ep"]) / pb + 0.25) % 0.5 - 0.25
            keep = (abs(ph) > 0.067) & (
                abs(y - np.median(y[abs(ph) > 0.067], axis=0)) < 18000
            ).all(1)
            t, y = t[keep], y[keep]
            groups = np.rint(t * 144).astype(int)
            _, i, n = np.unique(groups, return_index=True, return_counts=True)
            keep = n >= 3

            def combine(a):
                return (np.add.reduceat(a, i) / n)[keep]

            x = combine(t)
            flux = np.column_stack([combine(k) for k in y.T])
            phase = (x - e + 0.5 * p) % p - 0.5 * p
            data.append((sector, mode, x, flux, phase))
    return sorted(data), pb, width, p


def sinus(t, f):
    a = t * 2 * np.pi * f
    return np.column_stack([np.sin(a), np.cos(a)])


def fit(data, pb, width, p, mask=0.4, nmodes=32, training=False):
    # Per-sector nuisance fit in stellar phase plus a piecewise linear baseline.
    # Discard spline columns with no support on retained dates.
    parts = []
    times = []
    curves = []
    valid = []
    sector = []
    phases = []
    tests = []
    begin = 0
    for s, mode, t, y, dt in data:
        k = np.abs(dt) > mask
        b = np.column_stack(
            [sinus(t, i / pb) for i in range(1, 6)]
            + [
                np.maximum(
                    0,
                    1
                    - abs(
                        t[:, None]
                        - np.arange(np.floor(t.min()), np.ceil(t.max()) + 2, 2)
                    )
                    / 2,
                )
            ]
        )
        b = b[:, np.linalg.norm(b[k], axis=0) > 1.0]
        inv = np.linalg.pinv(b[k], rcond=0.001)
        parts.append((slice(begin, begin + len(k)), k, b, inv))
        begin += len(k)
        times.extend(t)
        curves.extend(y)
        valid.extend(k)
        sector.extend([s] * len(t))
        phases.extend(dt)
        tests.extend([mode == "test"] * len(t))

    t = np.array(times)
    dt = np.array(phases)
    s = np.array(sector)
    check = np.array(tests)
    ok = np.array(valid)

    def project(x):
        y = np.empty_like(x)
        for q, k, b, inv in parts:
            y[q] = x[q] - b @ (inv @ x[q][k])
        return y

    y = project(np.array(curves))
    z = y.copy()
    bank = []
    freq = []
    events = []
    snap = []
    for count in range(nmodes + 1):
        m = abs(dt) < width
        if not training and count in [0, 1, 2, 4, 8, 16, 24, 32]:
            u = []
            for sector in np.unique(s[m]):
                v = m & (s == sector)
                if v.sum() < 10:
                    continue
                a = -np.mean(z[v], axis=0)
                test = int(check[v][0])
                events.append(
                    dict(
                        mask=mask,
                        modes=count,
                        test=test,
                        sector=sector,
                        n=v.sum(),
                        pdc=a[0],
                        sap=a[1],
                    )
                )
                if test:
                    u.append(a)
            u = np.array(u)
            print(
                count,
                np.round(np.std(z[ok], axis=0)),
                np.round(np.mean(u, axis=0)),
                np.sum(u > 0, axis=0),
                flush=True,
            )
            for j in range(-10, 11):
                v = (dt >= j * 0.025 - 0.0125) & (dt < j * 0.025 + 0.0125) & check
                a = -np.mean(z[v], axis=0)
                snap.append(
                    dict(
                        mask=mask,
                        modes=count,
                        offset=j * 0.025,
                        n=v.sum(),
                        pdc=a[0],
                        sap=a[1],
                    )
                )
        if count == nmodes:
            break
        lr = LombScargle(t[ok], z[ok, 0], fit_mean=False, center_data=False)
        f, h = lr.autopower(
            method="fast",
            minimum_frequency=0.20,
            maximum_frequency=8.0,
            samples_per_peak=5,
        )
        peak = f[np.argmax(h)]
        step = f[1] - f[0]
        nu = minimize_scalar(
            lambda x: -lr.power(x, method="cython"),
            bounds=[peak - step, peak + step],
            method="bounded",
            options=dict(xatol=1e-10),
        ).x
        bank.append(project(sinus(t - t.mean(), nu)))
        A = np.column_stack(bank)
        coef = np.linalg.lstsq(A[ok], y[ok], rcond=1e-7)[0]
        z = y - A @ coef
        freq.append(
            dict(
                mask=mask,
                order=count + 1,
                frequency=nu,
                cycles=nu * p,
                pdc=np.linalg.norm(coef[-2:, 0]),
                sap=np.linalg.norm(coef[-2:, 1]),
            )
        )
    if training:
        return t.mean(), freq, coef
    return freq, events, snap


if __name__ == "__main__":
    data = getdata()
    result = [fit(*data, mask=mask) for mask in [0.4, 0.24]]
    for name, vals in zip(["freq", "wave", "shape"], zip(*result)):
        write("rx" + name + ".csv", sum(vals, []))
