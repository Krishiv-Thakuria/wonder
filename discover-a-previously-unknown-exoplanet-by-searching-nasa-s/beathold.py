"""Evaluate fixed Kepler forecasts. The control systems never enter the survey maxima."""

from collections import defaultdict
from beatlist import read, write
from beatprofile import profiles, mapped, extract, durations, np, step, start

trials = 8192


def shifted(prof, clock, cycle, phase, offset):
    sign = int(clock["sign"])
    p, e, d, mode = [float(clock[k]) for k in ("period", "epoch", "width", "mode")]
    b = durations.index(d)
    a = prof[b, mapped(d, mode, cycle, phase)]
    total = np.zeros((offset.shape[1], 2))
    counts = np.zeros(len(total), int)
    for q in np.unique(a[:, 2].astype(int)):
        if not q:
            continue
        ok = np.flatnonzero(a[:, 2] == q)
        left, right = int(ok[0]), int(ok[-1])
        # Translate by a fraction of the trial period in unwarped coordinates.
        # Include times just outside the endpoints that round into the segment.
        lower = start + (left - 1) * step
        upper = start + (right + 1) * step
        base = (e + p * offset[q - 1] - lower) % p + lower
        for j in range(1 + int((upper - lower) / p)):
            ix = np.floor((base + p * j - start) / step + 0.5).astype(int)
            inrange = ix <= right
            row = np.where(inrange & (ix >= left))[0]
            ii = ix[row]
            assert np.all((a[ii, 2] == 0) | (a[ii, 2] == q))
            total[row] += a[ii, :2]
            counts[row] += a[ii, 2] > 0
    both = total * sign / np.sqrt(np.maximum(1, counts))[:, None]
    return both, counts


def one(kic, rows, part="test"):
    prof, cycle, phase = profiles(kic, part)
    rng = np.random.default_rng(81600 + int(kic))
    offset = np.column_stack((np.zeros(18), rng.uniform(size=(18, trials))))
    answers, events, sim = [], [], []
    for r in rows:
        d = float(r["width"])
        t, q, v = extract(prof, durations.index(d), r, cycle, phase)
        n = len(t)
        both, counts = shifted(prof, r, cycle, phase, offset)
        assert counts[0] == n and np.allclose(
            both[0], v.sum(axis=0) / np.sqrt(max(1, n))
        )
        weak = both.min(axis=1)
        omit = (v.sum(axis=0) - v.max(axis=0)).min() / np.sqrt(n - 1) if n > 1 else 0.0
        answers.append(
            dict(
                **r,
                valid=n,
                nq=len(np.unique(q)),
                positive=int(np.sum(v.min(axis=1) > 0)),
                held_pdc=both[0, 0],
                held_sap=both[0, 1],
                weak=weak[0],
                omit=omit,
                own=int(np.sum(weak[1:] >= weak[0])),
            )
        )
        sim.append(weak[1:])
        for mid, qu, z in zip(t, q, v):
            events.append(
                dict(
                    kic=kic,
                    sign=r["sign"],
                    rank=r["rank"],
                    t=mid,
                    q=qu,
                    pdc=z[0],
                    sap=z[1],
                )
            )
    return answers, events, sim


def evaluate():
    pred = defaultdict(list)
    for v in read("beatpred.csv"):
        pred[v["kic"]].append(v)
    maxima = np.full((2, 2, trials), -np.inf)
    a, ev = [], []
    tails = []
    for r in read("beatstars.csv"):
        k = r["kic"]
        rows, events, sim = one(k, pred[k])
        ev.extend(events)
        if not rows:
            continue
        localmax = np.max(sim, axis=0)
        if not r["hidden"]:
            for j, x in enumerate(sorted(localmax, reverse=True)[:32], 1):
                tails.append(dict(kic=k, position=j, maximum=x))
        for v, s in zip(rows, sim):
            v["field_ge"] = int(np.sum(localmax >= v["weak"]))
            v["control"] = int(bool(r["hidden"]))
            if not v["control"]:
                j = int(int(v["sign"]) < 0)
                maxima[1, j] = np.maximum(maxima[1, j], s)
                if int(v["rank"]) == 1:
                    maxima[0, j] = np.maximum(maxima[0, j], s)
            a.append(v)
        print(k, len(rows), max([v["weak"] for v in rows], default=None), flush=True)
    for v in a:
        basic = (
            v["positive"] >= 3 and v["nq"] >= 2 and v["weak"] >= 3.5 and v["omit"] >= 2
        )
        v["basic"] = int(basic)
        # Supplementary diagnostic. These flags do not affect either original rule.
        v["field_flag"] = int(
            not v["control"]
            and basic
            and 44 * (1 + v["field_ge"]) / (trials + 1) <= 0.05
        )
        for i, leg in enumerate(("first", "all")):
            use = not v["control"] and (i == 1 or int(v["rank"]) == 1)
            ne = int(np.sum(maxima[i].max(axis=0) >= v["weak"]))
            v[leg + "_ge"] = ne if use else ""
            v[leg + "_pass"] = int(use and basic and ne <= 408)
    write("beattest.csv", a)
    write("beattails.csv", tails)
    write("beatevents.csv", ev)
    write(
        "beatmax.csv",
        [
            dict(draw=j + 1, first_dip=d, first_rise=r, all_dip=D, all_rise=R)
            for j, (d, r, D, R) in enumerate(maxima.reshape(4, trials).T)
        ],
    )
    print("passed", sum(v["first_pass"] for v in a), sum(v["all_pass"] for v in a))


if __name__ == "__main__":
    evaluate()
