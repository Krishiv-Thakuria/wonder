"""Test the exact fixed moving-star paths on quarters withheld in cbscan.
The six other, known planet systems are kept out of all survey reference distributions.
"""

from collections import defaultdict
import sys
import numpy as np
from beatlist import read, write
from cbflux import start, dt, prepare, profile, widths, leg, lookup

trials = 8192


def events(frame, r):
    p = float(r["period"])
    i = np.arange(int(np.ceil(1500 / p)) + 1)
    pix = np.floor(float(r["phase"]) + i * (p * 50) + 0.5).astype(int)
    pix = pix[pix < len(frame)]
    ok = frame[pix, 2] > 0
    i = np.flatnonzero(ok)
    pix = pix[ok]
    v = frame[pix, :2].astype(float) * int(r["sign"])
    q = frame[pix, 2].astype(int) - 1
    return i, start + dt * pix, q, v


def shifted(frame, r, offset):
    p = float(r["period"])
    e = float(r["epoch"])
    counts = np.zeros(offset.shape[1], int)
    total = np.zeros((offset.shape[1], 2))
    for label in np.unique(frame[:, 2]).astype(int):
        if not label:
            continue
        ok = np.flatnonzero(frame[:, 2] == label)
        left, right = ok[0], ok[-1]
        lower = start + (left - 1) * dt
        upper = start + (right + 1) * dt
        base = (e + p * offset[label - 1] - lower) % p + lower
        for j in range(1 + int((upper - lower) / p)):
            ix = np.floor((base + p * j - start) / dt + 0.5).astype(int)
            row = np.flatnonzero((ix >= left) & (ix <= right))
            z = frame[ix[row]]
            assert ((z[:, 2] == 0) | (z[:, 2] == label)).all()
            total[row] += z[:, :2]
            counts[row] += z[:, 2] > 0
    return total * int(r["sign"]) / np.sqrt(np.maximum(1, counts))[:, None], counts


def eventrows(r, frame, part):
    i, t, q, z = events(frame, r)
    if part == "train":
        lookup(frame, r)
    assert all(leg(x) == part for x in q)
    rows = [
        dict(
            kic=r["kic"],
            rank=r["rank"],
            sign=r["sign"],
            part=part,
            cycle=j,
            projected=m,
            q=x,
            pdc=a,
            sap=b,
        )
        for j, m, x, (a, b) in zip(i, t, q, z)
    ]
    return rows, q, z


def evaluate(v, rows, part, phase=False):
    k = v["kic"]
    if phase:
        import cbphase

        series = cbphase.raw(v, part)
        bank = cbphase.widths
    else:
        series = prepare(v, part)
        bank = widths
    rng = np.random.default_rng(71000 + int(k))
    offsets = np.column_stack((np.zeros(18), rng.uniform(size=(18, trials))))
    answers, ev, sim = [], [], []
    shifts = defaultdict(list)
    for r in rows:
        shifts[float(r["shift"])].append(r)
    for shift, group in shifts.items():
        if phase:
            data = cbphase.build(v, series, float(group[0]["speed"]))
        else:
            data = profile(series, shift)
        for r in group:
            frame = data[bank.index(float(r["width"]))]
            records, q, z = eventrows(r, frame, part)
            ev.extend(records)
            if part == "train":
                continue
            scores, n = shifted(frame, r, offsets)
            assert n[0] == len(q) and np.allclose(
                scores[0], z.sum(0) / np.sqrt(max(1, len(q)))
            )
            weak = scores.min(1)
            omit = (
                (z.sum(0) - z.max(0)).min() / np.sqrt(len(q) - 1) if len(q) > 1 else 0.0
            )
            pos = z.min(1) > 0
            basic = (
                sum(pos) >= 3 and len(set(q[pos])) >= 2 and weak[0] >= 3.5 and omit >= 2
            )
            answers.append(
                dict(
                    **r,
                    held_n=len(q),
                    held_nq=len(set(q)),
                    held_positive=int(sum(pos)),
                    held_positive_q=len(set(q[pos])),
                    held_pdc=scores[0, 0],
                    held_sap=scores[0, 1],
                    held_score=weak[0],
                    held_omit=omit,
                    own=int(sum(weak[1:] >= weak[0])),
                    basic=int(basic),
                )
            )
            sim.append(weak[1:])
    return answers, ev, sim


def run():
    control = "--controls" in sys.argv
    phase = "--phase" in sys.argv
    tag = ("phase" if phase else "cb") + ("control" if control else "")
    fields = read("cbcontrols.csv" if control else "cbstars.csv")
    preds = read(tag + "pred.csv")
    part = "train" if "--train" in sys.argv else "test"
    out, ev = [], []
    keys = ["first_dip", "first_rise", "all_dip", "all_rise"]
    maxima = {k: np.full(trials, -np.inf) for k in keys}
    for v in fields:
        k = v["kic"]
        choose = [r for r in preds if r["kic"] == k]
        if not choose:
            continue
        a, b, s = evaluate(v, choose, part, phase)
        ev += b
        for r, ref in zip(a, s):
            sign = "dip" if r["sign"] == "1" else "rise"
            for cat in ["first", "all"]:
                if cat == "first" and r["rank"] != "1":
                    continue
                key = cat + "_" + sign
                np.maximum(maxima[key], ref, out=maxima[key])
            out.append(r)
        print(
            k,
            len(b),
            round(max([r["held_score"] for r in a], default=0), 2),
            flush=True,
        )
    write(tag + part + "events.csv", ev)
    if part == "train":
        return
    assert all(np.isfinite(x).all() for x in maxima.values())
    for r in out:
        for cat in ["first", "all"]:
            z = int(
                sum(
                    np.maximum(maxima[cat + "_dip"], maxima[cat + "_rise"])
                    >= r["held_score"]
                )
            )
            applies = cat == "all" or r["rank"] == "1"
            r[cat + "_ge"] = z if applies else ""
            r[cat + "_pass"] = int(applies and r["basic"] and z <= 408)
    write(tag + "test.csv", out)
    write(
        tag + "max.csv",
        [dict(id=i + 1, **{k: maxima[k][i] for k in keys}) for i in range(trials)],
    )
    for sign in ("1", "-1"):
        z = [r for r in out if r["sign"] == sign]
        top = max(z, key=lambda r: r["held_score"])
        print(
            sign,
            len(z),
            sum(r["basic"] for r in z),
            sum(r["first_pass"] for r in z),
            sum(r["all_pass"] for r in z),
            top["kic"],
            top["period"],
            top["held_score"],
        )


if __name__ == "__main__":
    run()
