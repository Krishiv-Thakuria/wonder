"""Slide the stellar positions past a fixed CM Dra trajectory.

A counterfactual light curve check. The planetary path and all removed
eclipses stay fixed. This does not integrate a different physical orbit.
"""

from cmrace import sets, dates, j
from cmshape import (
    np,
    initial,
    sky,
    pair,
    ab,
    inc,
    ratio,
    rad,
    re,
    occult,
    residual,
    loss,
    write,
    source,
    p,
    e,
)
from cmwindow import ep, pb
import sys

N = 1024
phase = np.arange(-N // 2, N // 2) / N
cycles = {int(r["sector"]): int(r["cycle"]) for r in source("cmwindow.csv")}
cycles[56] = 19


def data(s):
    if s == 56:
        name = next(
            v["name"] for v in source("cmdra_files.csv") if int(v["sector"]) == s
        )
        t, y = j.load(name)
    else:
        t, y, _ = j.series(s)
    x = t - (e + p * cycles[s])
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    sig = j.mad(np.diff(y[sep > 0.065, 1]), scale="normal") / np.sqrt(2)
    keep = (abs(x) <= 0.50) & (sep > 0.065)
    u = t[keep]
    z = y[keep, 1]
    ref = j.reference(t, y, u, 6)[:, 1]
    chunks = np.split(np.arange(len(u)), np.where(np.diff(u) > 0.02)[0] + 1)
    intervals = [a for a in chunks if len(a) >= 36]
    idx = np.concatenate(intervals)
    group = np.repeat(np.arange(len(intervals)), [len(a) for a in intervals])
    return u[idx], z[idx], ref[idx], np.full(len(idx), sig), group


def scan(s, vec, size):
    u, z, ref, sig, group = data(s)
    x = (u - u.mean()) * 4
    f = np.linspace(0, 1.16, 40001)
    interp = [
        L * 1.0e6 * occult(f, size * re / r, 0.45, 0.0)
        for r, L in zip(rad, [0.545, 0.455])
    ]
    dt = 2 * np.arange(-1, 2) / (3 * 1440)
    tt = (u[:, None] + dt).ravel()
    xp, yp, zp = sky(tt, vec).T
    assert min(zp) > 0
    out = []
    for block in np.array_split(phase, 32):
        xt, zt = pair(tt + block[:, None] * pb)
        d = np.zeros_like(xt)
        for k in [0, 1]:
            a = (1 - 2 * k) * ab * ratio[k]
            g = np.hypot(xp + a * xt, yp + a * zt * np.cos(inc)) / rad[k]
            d += np.interp(g, f, interp[k])
        out.append(d.reshape((len(block), len(u), 3)).mean(2))
    allmodels = np.vstack(out)
    scores = []
    for y in (z - ref, z):
        levels = np.array([np.median(y[group == k]) for k in np.unique(group)])
        flux = y - levels[group]

        def cost(r):
            return loss(residual(x, r, sig, group)).sum()

        scores.append(cost(flux) - np.array([cost(flux + v) for v in allmodels]))
    return np.array(scores), len(u)


def analyze(detail, counts):
    rows = []
    series = []
    for k, name in enumerate(["sap6", "sap0"]):
        col = np.array([detail[s][k] for s in dates])
        for i, v in enumerate(phase):
            series.append(
                dict(
                    method=name,
                    offset=v,
                    **{"s" + str(s): a for s, a in zip(dates, col[:, i])},
                )
            )

        def add(s, a, n, group):
            ix = a.argmax()
            zero = a[N // 2]
            record = dict(
                method=name,
                visit=s,
                group=group,
                n=n,
                actual=zero,
                best=a[ix],
                offset=phase[ix],
                minutes=phase[ix] * pb * 1440,
                rank=1 + sum(a > zero),
                median=np.median(a),
                opposite=a[0],
            )
            print(
                name,
                s,
                *(
                    round(record[u], 2)
                    for u in ("actual", "best", "minutes", "rank", "opposite")
                ),
                flush=True,
            )
            rows.append(record)

        for g, li in sets.items():
            for s in li:
                add(s, detail[s][k], counts[s], g)
            if len(li) > 1:
                add(
                    "combined",
                    col[np.isin(dates, li)].sum(0),
                    sum(counts[s] for s in li),
                    g,
                )
        add("combined", col.sum(0), sum(counts.values()), "all")
    write("cmrotate.csv", rows)
    write("cmrotategrid.csv", series)


def main():
    r = next(r for r in source("cmrace_sap6.csv") if r["model"] == "forward")
    x = np.array([float(r["x" + str(i)]) for i in range(7)])
    vec = initial(1, x[:6])
    detail = {}
    counts = {}
    for s in dates:
        detail[s], counts[s] = scan(s, vec, x[6])
        print(s, counts[s], flush=True)
    analyze(detail, counts)


if __name__ == "__main__":
    main()
