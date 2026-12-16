"""Refit a single CM Dra trajectory including the early trouble spots and sector 56."""

from cmshape import (
    np,
    source,
    write,
    array,
    statekeys,
    param,
    loss,
    objective,
    fit,
    initial,
    e,
    p,
)
from cmwindow import series, load, ep, pb
from cmlong import reference
from scipy.stats import median_abs_deviation as mad
import sys


def blocks(s):
    if s in [24, 25]:
        return [(3.4, 11.7)]
    if s == 26:
        return [(-13, -1.5), (2.5, 11.7)]
    return [(-10, -1), (1, 10)]


def data(key, w):
    visits = {
        int(v["sector"]): int(v["cycle"])
        for v in source("cmwindow.csv")
        if int(v["sector"]) >= 16
    }
    visits[56] = 19
    k = ["pdc", "sap"].index(key)
    out = []
    for s, n in sorted(visits.items()):
        if s == 56:
            name = next(
                v["name"] for v in source("cmdra_files.csv") if int(v["sector"]) == s
            )
            t, y = load(name)
        else:
            t, y, _ = series(s)
        sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
        x = (t - e - p * n) * 24
        sig = mad(np.diff(y[sep > 0.064, k]), scale="normal") / np.sqrt(2)
        for j, (l, h) in enumerate(blocks(s)):
            take = (x >= l) & (x <= h) & (sep > 0.047 + 1 / 1440)
            u = t[take]
            z = y[take, k].copy()
            if w:
                z -= reference(t, y, u, w)[:, k]
            dt = (u - u.mean()) * 6
            out.extend(
                (v, q, r, sig, s, j, 2 * s + j)
                for v, q, r in zip(u, dt, z - np.median(z))
            )
    a = np.array(out)
    assert len(np.unique(a[:, -1])) == 32
    return a


def run(key, w):
    d = data(key, w)
    out = []
    detail = []
    for way in [1, -1]:
        row = next(
            r for r in source("cmshape.csv") if r["key"] == key and int(r["way"]) == way
        )
        q = array(row, param)
        obj, model, base = objective(d, way)
        for i, delay in enumerate([None, 0, 22, 44, 65, -42, -110]):
            start = q.copy()
            if delay is not None:
                # Perturb the average orbital period to put the early cluster near different timings.
                start[1] -= delay / 31
                sol, gain, nfev = fit(d, way, start, nfev=52)
            else:
                sol = q.copy()
                nfev = 0
            changes = loss(base) - loss(obj(sol))
            groups = np.unique(d[:, -1])
            total = changes.sum()
            out.append(
                dict(
                    key=key,
                    ref=w,
                    way=way,
                    seed=i,
                    nfev=nfev,
                    gain=total,
                    count=len(d),
                    **dict(zip(param, sol)),
                    **dict(zip(statekeys, initial(way, sol[:6]))),
                )
            )
            for j in groups:
                a = d[:, -1] == j
                detail.append(
                    dict(
                        key=key,
                        ref=w,
                        way=way,
                        seed=i,
                        sector=int(j) // 2,
                        block=int(j) % 2,
                        gain=changes[a].sum(),
                        n=a.sum(),
                    )
                )
            write(f"cmjoint_{key}{w}.csv", out)
            write(f"cmjointparts_{key}{w}.csv", detail)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
