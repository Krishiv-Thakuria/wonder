"""Compare each frozen crossing pair to other opportunities at identical binary phases."""

from cmwindow import np, series, tracks, predicted, pb, ep, write, source
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation as mad
from math import prod
from itertools import combinations


def event(t, y, s, star, n, c, d, shift):
    v = t - shift * pb
    x = (v - c) * 1440
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    ok = (abs(x) <= 130) & (sep > 0.047)
    x = x[ok]
    z = y[ok]
    u = v[ok]
    central = (abs(x) < 0.5 * d * 1440) & (abs(tracks(u, star)) < 0.210)
    off = abs(x) > max(42, 0.64 * d * 1440)
    if central.sum() < 14 or off.sum() < 25:
        return
    drops = []
    for a in z.T:
        b = a - np.median(a[off])
        sig = mad(np.diff(a), scale="normal") / np.sqrt(2)
        F = np.column_stack([np.ones(len(x)), x / 100])
        q = least_squares(
            lambda pars: (F[off] @ pars - b[off]) / sig,
            [0, 0],
            loss="soft_l1",
            f_scale=1.8,
        )
        drops.append(np.median(F[central] @ q.x - b[central]))
    return dict(
        sector=s,
        star=star + 1,
        cycle=n,
        shift=shift,
        center=c + shift * pb,
        inside=sum(central),
        left=sum(off & (x < 0)),
        right=sum(off & (x > 0)),
        pdc=drops[0],
        sap=drops[1],
        weak=min(drops),
    )


def measure():
    data = []
    for s in [76, 78, 79, 82, 83, 84, 85]:
        t, y, exp = series(s)
        dates = list(predicted(s))
        assert len(dates) == 2
        for shift in range(-24, 25):
            r = [event(t, y, s, *v, shift) for v in dates]
            if all(r):
                data.extend(r)
    write("cmphase_events.csv", data)


def summarize():
    events = source("cmphase_events.csv")
    ranks = []
    for s in sorted(set(int(v["sector"]) for v in events)):
        tab = [r for r in events if int(r["sector"]) == s]
        b = []
        for shift in sorted(set(int(v["shift"]) for v in tab)):
            q = [float(r["weak"]) for r in tab if int(r["shift"]) == shift]
            assert len(q) == 2
            b.append(
                dict(
                    sector=s, shift=shift, a=q[0], b=q[1], mean=np.mean(q), weak=min(q)
                )
            )
        q = next(r for r in b if r["shift"] == 0)
        ranks.append(
            dict(
                **q,
                total=len(b),
                rank_mean=sum(v["mean"] >= q["mean"] for v in b),
                rank_weak=sum(v["weak"] >= q["weak"] for v in b),
            )
        )
    write("cmphase_ranks.csv", ranks)
    for r in ranks:
        print(
            r["sector"],
            round(r["a"]),
            round(r["b"]),
            r["rank_mean"],
            r["rank_weak"],
            r["total"],
        )
    out = []
    for key in ["mean", "weak"]:
        for exclude in [0] + [v["sector"] for v in ranks]:
            terms = [r for r in ranks if r["sector"] != exclude]
            distribution = np.ones(1, dtype=np.int64)
            score = sum(v["rank_" + key] - 1 for v in terms)
            total = prod(v["total"] for v in terms)
            for v in terms:
                distribution = np.convolve(
                    distribution, np.ones(v["total"], dtype=np.int64)
                )
            assert distribution.sum() == total
            left = int(distribution[: score + 1].sum())
            tail = left / total
            out.append(
                dict(
                    key=key,
                    exclude=exclude,
                    sum_rank=score + len(terms),
                    n=len(terms),
                    lower=left,
                    total=total,
                    tail=tail,
                    adjusted=min(1.0, tail * 216 * 2),
                )
            )
        a = out[-len(ranks) - 1 :]
        print(key, a[0], max(r["adjusted"] for r in a))
    write("cmphase_test.csv", out)


if __name__ == "__main__":
    import sys

    if "--saved" not in sys.argv:
        measure()
    summarize()
