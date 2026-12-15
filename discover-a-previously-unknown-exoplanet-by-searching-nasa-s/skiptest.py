"""Predict long-period transits in TESS sectors set aside from clock generation."""

from skipcycles import series, profile, origin, day, np, read, write, base, unmask
from collections import defaultdict

trials = 8192


def evaluate(row, pred, part="test"):
    used = [[] for _ in pred]
    sims = np.zeros((len(pred), trials, 2))
    events = []
    for s, t, y in series(row, part):
        shift = np.random.default_rng(1170077 + s).random(trials)
        l = int(np.ceil((t[0] - origin) * day))
        u = int(np.floor((t[-1] - origin) * day)) + 1
        ts = origin + np.arange(l, u) / day
        for d in sorted(set(float(r["width"]) for r in pred)):
            z = profile(t, y, ts, d).astype("f4")
            good = (z != 0).any(axis=1)
            loc = np.flatnonzero(good)
            if not len(loc):
                continue
            new = (shift * len(loc)).astype(int)
            for i, r in enumerate(pred):
                if float(r["width"]) != d:
                    continue
                a, b, h = map(int, (r["first"], r["last"], r["steps"]))
                p = (b - a) / h
                sign = int(r["sign"])
                j = np.arange(
                    int(np.floor((l - a) / p)) - 1, int(np.ceil((u - a) / p)) + 1
                )
                idx = np.floor(a + j * p + 0.5).astype(int) - l
                for ix in idx[(idx >= 0) & (idx < u - l)]:
                    if not good[ix]:
                        continue
                    observed = z[ix].astype(float) * sign
                    used[i].append(observed)
                    events.append(
                        dict(
                            tic=r["tic"],
                            sign=sign,
                            rank=r["rank"],
                            sector=s,
                            t=ts[ix],
                            pdc=observed[0],
                            sap=observed[1],
                        )
                    )
                    # Circular shifts through the valid centers only, preserving coverage.
                    draws = loc[(new + np.searchsorted(loc, ix)) % len(loc)]
                    sims[i] += z[draws] * sign
    out = []
    for i, r in enumerate(pred):
        v = np.array(used[i]).reshape(-1, 2)
        n = len(v)
        pos = int(sum(v.min(axis=1) > 0))
        both = v.sum(axis=0) / np.sqrt(max(1, n))
        weak = both.min()
        omit = min(v.sum(axis=0) - v.max(axis=0)) / np.sqrt(n - 1) if n >= 2 else 0.0
        sims[i] /= np.sqrt(max(1, n))
        out.append(
            dict(
                **r,
                windows=n,
                positive=pos,
                held_pdc=both[0],
                held_sap=both[1],
                weak=weak,
                leave=omit,
                exceed=int(sum(sims[i].min(axis=1) >= weak)),
                basic=int(pos >= 3 and weak >= 3.5 and omit >= 2),
            )
        )
    return out, events, sims.min(axis=2)


def batch(control):
    label = "skipcontrol" if control else "skip"
    rows = read(base / "sample109.csv")
    bystar = defaultdict(list)
    for r in read("skipcontrols.csv" if control else "skiptrain.csv"):
        bystar[r["tic"]].append(r)
    records = []
    ev = []
    maxima = np.full((2, 2, trials), -np.inf)
    for r in rows:
        k = r["tic"]
        if not bystar[k]:
            continue
        results, events, shifted = evaluate(unmask(r) if control else r, bystar[k])
        print(r["toi"], max(v["weak"] for v in results), flush=True)
        records.extend(results)
        ev.extend(events)
        for v, s in zip(results, shifted):
            if v["windows"] < 3:
                continue
            j = int(int(v["sign"]) < 0)
            maxima[1, j] = np.maximum(maxima[1, j], s)
            if int(v["rank"]) == 1:
                maxima[0, j] = np.maximum(maxima[0, j], s)
    for v in records:
        for i, group in enumerate(["first", "full"]):
            applies = not control and (i or int(v["rank"]) == 1) and v["windows"] >= 3
            count = int(sum(maxima[i].max(axis=0) >= v["weak"]))
            v[group + "_ge"] = count if applies else ""
            v[group + "_pass"] = int(applies and v["basic"] and count <= 408)
    write(label + "held.csv", records)
    write(label + "events.csv", ev)
    if not control:
        write(
            "skipmax.csv",
            [
                dict(trial=j + 1, first_dip=d, first_rise=r, full_dip=D, full_rise=R)
                for j, (d, r, D, R) in enumerate(maxima.reshape(4, trials).T)
            ],
        )
        print(
            "passes",
            sum(v["first_pass"] for v in records),
            sum(v["full_pass"] for v in records),
        )


if __name__ == "__main__":
    batch(False)
    batch(True)
