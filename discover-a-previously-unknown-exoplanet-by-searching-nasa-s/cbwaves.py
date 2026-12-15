"""Fit stellar waves with all putative crossings hidden and propagate through the same calendar masks."""

import sys

from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from beatlist import write
from cbflux import dt, fold, leg, np, path, read, start
from cbinterleave import passes


def raw(v, r, q):
    b, e = float(v["p"]), float(v["t0"])
    p, t0, d, h = [float(r[k]) for k in ("period", "epoch", "width", "shift")]
    f = path(v["kic"], q)
    if not f.exists():
        return
    with np.load(f) as z:
        t, y = z["t"], z["y"].T.astype(float)
    a = fold(t, e, b)
    good = (abs(a) > 0.8 * float(v["pwidth"]) + 0.032 / b) & (
        abs(fold(a, float(v["sep"]), 1)) > 0.8 * float(v["swidth"]) + 0.032 / b
    )
    t, y, a = t[good], y[good], a[good]
    if len(t) < 300:
        return
    x = t + h * np.sin(2 * np.pi * a)
    # No points inside a projected half-width of 0.9 d_model influence the model, even in gaps.
    outside = abs(fold(x, t0, p)) * p > 0.9 * d
    y = 1.0e6 * (y / np.median(y[outside], axis=0) - 1)
    z = t - t.mean()
    X = np.column_stack(
        [np.ones(len(t)), z, z * z]
        + [fn(a * 2 * np.pi * j) for j in range(1, 7) for fn in [np.cos, np.sin]]
    )
    return t, x, y, X, outside


def regress(X, y, use):
    return X @ np.linalg.lstsq(X[use], y[use], rcond=1.0e-9)[0]


def best(t, y):
    f = np.arange(0.20, 3.0, 1 / (12 * np.ptp(t)))
    ls = LombScargle(t, y)
    power = ls.power(f)
    i = power.argmax()
    edge = f[1] - f[0]
    opt = minimize_scalar(
        lambda h: -ls.power(h),
        bounds=(f[i] - edge, f[i] + edge),
        method="bounded",
        options={"xatol": 1.0e-10},
    )
    return opt.x, -opt.fun


def wave(t, x, y, X, use):
    freq = []
    fit = regress(X, y, use)
    for _ in range(6):
        f, power = best(t[use], (y - fit)[use, 0])
        freq.append(f)
        X = np.column_stack((X, np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)))
        fit = regress(X, y, use)
    return fit, freq


def contrast(x, y, a):
    ix = np.floor((x - start) / dt + 0.5)
    center = round((a - start) / dt)
    u = ix - center
    masks = [(u >= -10) & (u <= -4), abs(u) <= 3, (u >= 4) & (u <= 10)]
    if min(sum(g) for g in masks) < 2:
        return None
    xr = np.array([x[g].mean() for g in masks])
    left, inside, right = [y[g].mean(0) for g in masks]
    return left + (right - left) * (xr[1] - xr[0]) / (xr[2] - xr[0]) - inside


def measure():
    stars = {v["kic"]: v for v in read("cbstars.csv")}
    events = read("cbinterleave.csv")
    out = []
    powerrows = []
    folded = []
    for z in [5, 6]:
        r = passes()[z]
        k = r["kic"]
        b, p = float(r["binary"]), float(r["period"])
        assert float(r["width"]) == 0.12
        data = {q: d for q in range(18) if (d := raw(stars[k], r, q)) is not None}
        ty = []
        for q, (t, x, y, X, use) in data.items():
            if leg(q) == "train":
                ty.append(np.column_stack([t[use], (y - regress(X, y, use))[use, 0]]))
        f, power = best(*np.vstack(ty).T)
        powerrows.append(
            dict(
                kic=k,
                binary=b,
                period=p,
                frequency=f,
                days=1 / f,
                cycles=f * p,
                binary_cycles=f * b,
                power=power,
            )
        )
        print(k, "masked training frequency", f, "cycles", f * p, "power", power)
        for q, (t, x, y, X, use) in data.items():
            fit, frequencies = wave(t, x, y, X, use)
            candidate = [
                v
                for v in events
                if int(v["id"]) == z and v["slot"] == "0" and int(v["q"]) == q
            ]
            for ev in candidate:
                mid, a = map(float, (ev["time"], ev["projected"]))
                measured = contrast(x, y, a)
                implied = contrast(x, fit, a)
                assert measured is not None
                band = abs(t - mid) <= 1.45
                for u, w, g, ok in zip(t[band] - mid, y[band], fit[band], use[band]):
                    folded.append(
                        dict(
                            kic=k,
                            part=leg(q),
                            cycle=ev["cycle"],
                            hours=u * 24,
                            pdc=w[0],
                            sap=w[1],
                            model_pdc=g[0],
                            model_sap=g[1],
                            fit_sample=int(ok),
                        )
                    )
                out.append(
                    dict(
                        kic=k,
                        q=q,
                        part=leg(q),
                        cycle=ev["cycle"],
                        model_n=sum(use),
                        peak=frequencies[0],
                        pdc=measured[0],
                        sap=measured[1],
                        model_pdc=implied[0],
                        model_sap=implied[1],
                        left_pdc=measured[0] - implied[0],
                        left_sap=measured[1] - implied[1],
                    )
                )
    write("cbfrequency.csv", powerrows)
    write("cbwave.csv", out)
    write("cbcurves.csv", folded)


def report():
    data = read("cbwave.csv")
    for k in ("10549576", "9971475"):
        for part in ["train", "test"]:
            a = [r for r in data if r["kic"] == k and r["part"] == part]
            y = np.array(
                [
                    [
                        r[c]
                        for c in (
                            "pdc",
                            "sap",
                            "model_pdc",
                            "model_sap",
                            "left_pdc",
                            "left_sap",
                        )
                    ]
                    for r in a
                ],
                float,
            )
            np.testing.assert_allclose(y[:, :2] - y[:, 2:4], y[:, 4:], atol=1.0e-7)
            print(
                k,
                part,
                len(a),
                "mean",
                np.round(y.mean(0)),
                "se",
                np.round(y[:, 4:].std(0, ddof=1) / np.sqrt(len(a))),
                "pred sign",
                sum(y[:, 2:4].min(1) > 0),
            )


if __name__ == "__main__":
    if "--measure" in sys.argv:
        measure()
    report()
