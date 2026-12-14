"""Train velocity sinusoids chronologically, score fixed predictions on later nights."""

import numpy as np, csv, collections
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

fields = (
    "bjd a_rv err_a_rv rv dlw ccf_rv ccf_fwhm ccf_bis halpha cai nad1 nad2 berv".split()
)


def data():
    db = collections.defaultdict(list)
    for row in csv.DictReader(open("carmenes.csv")):
        if row["spec_flag"] != "0":
            continue
        vals = [float(row[f] or "nan") for f in fields]
        if np.isfinite(sum(vals[:3])) and vals[2] > 0:
            db[row["object"]].append(vals)
    for k, v in sorted(db.items()):
        a = np.array(v)
        a = a[a[:, 2] < 3 * np.median(a[:, 2])]
        if len(a) < 45:
            continue
        days = a[:, 0].astype(int)
        nights = np.array([np.nanmedian(a[days == i], axis=0) for i in np.unique(days)])
        if len(nights) >= 45:
            yield k, nights


def trig(t, f):
    v = 2 * np.pi * f * t
    return np.column_stack((np.cos(v), np.sin(v)))


def fit(X, y, s):
    return np.linalg.lstsq(X / s[:, None], y / s, rcond=None)[0]


def analyze(k, a):
    t, y, s = a[:, :3].T
    n = int(0.72 * len(y))
    t = t - t[0]
    if t[n - 1] < 160:
        return
    s = np.hypot(s, np.median(s[:n]))
    X = np.column_stack((np.ones(len(y)), t / 365))
    freq = np.arange(1 / min(150, t[n - 1] / 3), 1 / 1.15, 1 / (10 * t[n - 1]))
    prev = []
    for step in (1, 2, 3):
        base = X @ fit(X[:n], y[:n], s[:n])
        resid = y - base
        model = LombScargle(t[:n], resid[:n], s[:n])
        power = model.power(freq, method="fast")
        i = power.argmax()
        f = minimize_scalar(
            lambda f: -model.power(f, method="cython"),
            bounds=(freq[i] - 0.08 / t[n - 1], freq[i] + 0.08 / t[n - 1]),
            method="bounded",
            options={"xatol": 1e-10},
        ).x
        Z = np.column_stack((X, trig(t, f)))
        coef = fit(Z[:n], y[:n], s[:n])
        pred = Z @ coef - base

        def center(z):
            return z[n:] - np.mean(z[n:])

        r, h = center(resid), center(pred)
        gain = 1 - np.sum((r - h) ** 2) / np.sum(r**2)
        corr = np.corrcoef(r, h)[0, 1]
        act = {}
        for name, z in zip(fields[3:], a[:, 3:].T):
            good = np.isfinite(z)
            if good.sum() < 20:
                continue
            act[name] = LombScargle(t[good], z[good]).power(f)
        ccf = act.pop("ccf_rv", 0)
        raw = act.pop("rv", 0)
        strongest = max(act, key=act.get)
        yield dict(
            star=k,
            nights=len(a),
            train=n,
            step=step,
            period=1 / f,
            amp=np.linalg.norm(coef[-2:]),
            power=model.power(f),
            gain=gain,
            corr=corr,
            raw=raw,
            ccf=ccf,
            tracer=strongest,
            activity=act[strongest],
            prior="|".join(prev),
            cut=a[n - 1, 0],
        )
        prev.append("%.7f" % (1 / f))
        X = Z


if __name__ == "__main__":
    rows = [r for k, a in data() for r in analyze(k, a)]
    rows.sort(key=lambda r: r["power"] * max(0, r["gain"]), reverse=True)
    with open("signals.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "fits")
    for r in rows[:25]:
        print(
            *(round(v, 3) if isinstance(v, float) else v for v in list(r.values())[:-1])
        )
