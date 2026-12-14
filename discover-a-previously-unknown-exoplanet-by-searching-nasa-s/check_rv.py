"""Compare HARPS velocity extractions and stellar indicators for HD 17970."""

import numpy as np, csv, requests
from pathlib import Path
from astropy.timeseries import LombScargle

url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/683/A125/table4&-c=02%2052%2019.6886%20-33%2027%2002.288&-c.rs=80&-out.all&-out.max=5000"


def data():
    f = Path("hd17970")
    if not f.exists():
        r = requests.get(url, timeout=45)
        r.raise_for_status()
        f.write_bytes(r.content)
    rows = [
        {k: v.strip() for k, v in r.items()}
        for r in csv.DictReader(
            (l for l in f.open() if not l.startswith("#") and l.strip()), delimiter="\t"
        )
        if r["Target"].strip() == "GJ3187"
        and float(r["Flag"]) == 0
        and r["DRVmlcnzp"].strip()
    ]
    print("unflagged spectra", len(rows))
    a = np.array(
        [
            [
                float(r[k] or "nan")
                for k in "BJD DRVmlcnzp e_DRVmlcnzp RVdrsnzp Halpha CRX dLW FWHMDRS BIS RHKp BERV".split()
            ]
            for r in rows
        ]
    )
    a = a[a[:, 2] < 15]
    return np.array(
        [
            np.nanmedian(a[a[:, 0].astype(int) == day], axis=0)
            for day in sorted(set(a[:, 0].astype(int)))
        ]
    ).T


def residual(t, y, e):
    X = np.column_stack([np.ones_like(t), t - t.mean(), t > 2457174])
    return y - X @ np.linalg.lstsq(X / e[:, None], y / e, rcond=None)[0]


def run(t, y, e, f0=1 / 72.215):
    z = residual(t, y, e)
    ls = LombScargle(t, z, e)
    f, v = ls.autopower(
        minimum_frequency=1 / 500, maximum_frequency=1 / 1.2, samples_per_peak=15
    )
    i = np.argmax(v)
    return [
        1 / f[i],
        v[i],
        ls.false_alarm_probability(v[i], maximum_frequency=1 / 1.2),
        np.linalg.norm(ls.model_parameters(f0)[1:]),
        ls.power(f0),
    ]


if __name__ == "__main__":
    a = data()
    t = a[0]
    print("nights", len(t))
    for i in [1, 3, 4, 5, 6, 7, 8, 9, 10]:
        m = np.isfinite(a[i])
        if m.sum() < 15:
            continue
        print(
            i,
            " ".join(
                "%.5g" % x
                for x in run(
                    t[m],
                    a[i, m],
                    np.hypot(1.5, a[2, m]) if i in (1, 3) else np.ones(m.sum()),
                )
            ),
        )
    print("years")
    for y in sorted(set(((t - 2451545) / 365.25).astype(int))):
        m = ((t - 2451545) / 365.25).astype(int) != y
        print(
            y + 2000,
            (~m).sum(),
            np.round(run(t[m], a[1, m], np.hypot(1.5, a[2, m]))[:2], 3),
        )
