"""Exploratory two-epoch consistency screen in Trifonov et al. 2020."""

from astropy.timeseries import LombScargle
import numpy as np
import csv, glob, collections


def obs():
    db = collections.defaultdict(list)
    ids = set()
    for f in sorted(glob.glob("short*.tsv")):
        for line in open(f):
            a = [s.strip() for s in line.split("\t")]
            if len(a) != 9 or not a[0].isdigit() or not a[-1].isdigit() or a[0] in ids:
                continue
            j = int(a[0])
            if 5646 <= j <= 6234 or 32543 <= j <= 32975 or 81292 <= j <= 81969:
                continue
            ids.add(a[0])
            if a[8] != "0":
                continue
            x = [float(s or "nan") for s in a[2:8]]
            if np.isfinite(sum(x[:3])) and 0 < x[2] < 15:
                db[a[1]].append(x)
    print(len(ids), "unique archive rows")
    if len(ids) != 210862:
        raise ValueError("Incomplete HARPS sample, retry rv_fetch.py")
    return db


def keys(x):
    return x.upper().replace(" ", "").replace("GLIESE", "GJ").replace("GL", "GJ")


def planets():
    d = collections.defaultdict(list)
    for r in csv.DictReader(open("rvps.csv")):
        for a in ["hostname", "hd_name", "hip_name"]:
            if r[a] and r["pl_orbper"]:
                d[keys(r[a])].append(float(r["pl_orbper"]))
    return d


def prep(rows):
    if len(rows) < 60:
        return
    a = np.array(sorted(rows))
    run = a[:, 0] > 2457174
    for m in [run, ~run]:
        if sum(m):
            for j in (1, 3, 4, 5):
                a[m, j] -= np.nanmedian(a[m, j])
    y = a[:, 1]
    mad = 1.4826 * np.median(abs(y))
    a = a[abs(y) < max(5 * mad, 10)]
    if len(a) < 60:
        return
    groups = np.unique(a[:, 0].astype(int))
    if len(groups) < 60:
        return
    night = np.array(
        [np.nanmedian(a[a[:, 0].astype(int) == i], axis=0) for i in groups]
    )
    return night.T


def clean(t, y):
    X = np.column_stack([np.ones_like(t), t - t.mean(), t > 2457174])
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def test(rows):
    a = prep(rows)
    if a is None:
        return
    t, y, e, alt, ha, bis = a
    if np.ptp(t) < 120:
        return
    e = np.hypot(e, 1.5)
    sel = np.arange(len(t)) < int(0.72 * len(t))
    if np.ptp(t[sel]) < 90:
        return
    z = clean(t[sel], y[sel])
    ls = LombScargle(t[sel], z, e[sel])
    freq, power = ls.autopower(
        minimum_frequency=1 / 80, maximum_frequency=1 / 1.2, samples_per_peak=10
    )
    j = power.argmax()
    f = freq[j]
    pred = ls.model(t, f)

    def corr(u, v, m):
        m = m & np.isfinite(u + v)
        if m.sum() < 6:
            return np.nan
        return np.corrcoef(clean(t[m], u[m]), clean(t[m], v[m]))[0, 1]

    def act(u):
        m = np.isfinite(u)
        if m.sum() < 15:
            return np.nan
        return LombScargle(t[m], clean(t[m], u[m])).power(f)

    v = clean(t[~sel], y[~sel])
    u = clean(t[~sel], pred[~sel])
    return dict(
        n=len(t),
        days=np.ptp(t),
        P=1 / f,
        power=power[j],
        K=np.linalg.norm(ls.model_parameters(f)[1:]),
        test_n=len(v),
        test_cor=corr(y, pred, ~sel),
        test_scale=u @ v / (u @ u),
        alt_cor=corr(alt, pred, ~sel),
        ha=act(ha),
        bis=act(bis),
    )


if __name__ == "__main__":
    cat = planets()
    out = []
    for k, r in obs().items():
        d = test(r)
        if d is None:
            continue
        known = sorted(set(cat[keys(k)]))
        out.append(dict(star=k, **d, known=" ".join(map(str, known))))
    out.sort(key=lambda r: -r["power"] * max(0, r["test_cor"]))
    with open("velocity.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=out[0], lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(len(out))
    for r in [r for r in out if not r["known"]][:16]:
        print(
            r["star"],
            *[
                round(r[k], 3)
                for k in [
                    "P",
                    "power",
                    "K",
                    "test_cor",
                    "test_scale",
                    "alt_cor",
                    "ha",
                    "bis",
                ]
            ],
        )
