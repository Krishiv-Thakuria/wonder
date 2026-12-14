"""Evaluate six frozen predictions per TIC on local baselines and adjacent phases."""

import numpy as np, sys
from pathlib import Path
from measure import load, write


def local(a, p, e, d):
    t, s, y, f = a[:, :4].T
    base = np.round((t - e) / p)
    out = []
    for n in np.unique(base):
        c = e + p * n
        sl = slice(*np.searchsorted(t, [c - 2 * d, c + 2 * d]))
        x = (t[sl] - c) / d
        m = abs(x) < 0.5
        b = abs(x) > 0.68
        if min((x < -0.68).sum(), (x > 0.68).sum()) < d * 300 or sum(m) < d * 440:
            continue
        vals = [n, s[sl][0]]
        for z in [y[sl], f[sl]]:
            keep = b.copy()
            for _ in range(2):
                trend = np.polyval(np.polyfit(x[keep], z[keep], 1), x)
                r = z - trend
                err = np.median(abs(r[keep])) * 1.4826
                keep = b & (abs(r) < 5 * max(1, err))
            vals.append(-np.mean(np.clip(r[m], -5 * err, 5 * err)))
        out.append(vals)
    return np.array(out).reshape(-1, 4)


def stat(x):
    if len(x) < 2:
        return 0
    return np.mean(x) * np.sqrt(len(x)) / max(np.std(x, ddof=1), 1)


def candidates(k):
    a = load(k)
    a = a[a[:, 0].argsort()]
    for row in np.loadtxt(k + ".out", delimiter=","):
        _, p, e, d, _, nt, _, train, nh, _, test, _, _, half = row
        if nt < 3 or nh < 1 or test < 1 or d / p > 0.07:
            continue
        q = local(a, p, e, d)
        if len(q) < 4:
            continue
        y = q[:, 2]
        raw = q[:, 3]
        h = q[:, 1] == max(a[:, 1])
        weakest = min(stat(np.delete(y, i)) for i in range(len(y)))
        yield dict(
            tic=k,
            period=p,
            epoch=e,
            duration=d,
            train=train,
            test=test,
            half=half,
            N=len(y),
            positive=sum(y > 0),
            depth=y.mean(),
            raw=raw.mean(),
            stat=stat(y),
            rawstat=stat(raw),
            weak=weakest,
            valid=sum(h),
            held=y[h].mean() if h.any() else 0,
        )


if __name__ == "__main__":
    ids = [
        l.split()[0]
        for l in Path(sys.argv[1]).read_text().splitlines()[: int(sys.argv[2])]
    ]
    rows = []
    for k in ids:
        if Path(k + ".out").exists():
            rows.extend(candidates(k))
    rows.sort(
        key=lambda r: min(r["weak"], r["rawstat"], r["test"]) if r["held"] > 0 else -99,
        reverse=True,
    )
    write("vetted.csv", rows)
