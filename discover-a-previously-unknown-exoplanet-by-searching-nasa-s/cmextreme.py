"""How often would comparison targets have multiple deepest same-phase dips?"""

from cmcontrol import np, source, write, defaultdict


def run():
    field = defaultdict(dict)
    for v in source("cmneighbors.csv"):
        field[v["sector"], v["star"], v["tic"]][int(v["shift"])] = float(v["depth"])
    keys = [k for k in sorted(field) if 0 in field[k] and k[2] != "199574208"]
    draws = 65536
    rng = np.random.default_rng(714224)
    bytic = defaultdict(list)
    raw = defaultdict(list)
    for s in sorted({k[0] for k in keys}):
        use = [k for k in field if k[0] == s and 0 in field[k]]
        joint = sorted(set.intersection(*(set(field[k]) for k in use)))
        i = np.r_[joint.index(0), rng.integers(len(joint), size=draws)]
        for k in sorted(use):
            if k not in keys:
                continue
            x = np.array([field[k][d] for d in joint])
            # Deepest among all available shifts of this target and crossing,
            # with only fully shared shifts eligible in the random draws.
            bytic[k[2]].append((x == max(field[k].values()))[i])
            raw[k[2]].append(x[i])
    counts = np.sort([np.sum(a, axis=0) for a in bytic.values()], axis=0)
    highest = counts[-1]
    for name, v in [
        ("highest", highest),
        ("second", counts[-2]),
        ("sum", counts.sum(0)),
    ]:
        print(name, v[0], (v >= v[0]).mean())
    rows = []
    for tic, values in bytic.items():
        k = np.sum(values, axis=0)
        d = np.mean(raw[tic], axis=0)
        a = dict(
            tic=tic,
            n=len(values),
            top=k[0],
            expect=np.mean(k[1:]),
            counttail=(k >= k[0]).mean(),
            anytail=(highest >= k[0]).mean(),
            mean=d[0],
            meantail=(d >= d[0]).mean(),
        )
        rows.append(a)
    rows.sort(key=lambda v: -v["top"])
    write("cmextreme.csv", rows)
    print(rows[0])
    for method in ("mean", "count"):
        bank = raw if method == "mean" else bytic
        probs = []
        for tic, a in bank.items():
            z = np.mean(a, axis=0)
            t = 1 - np.searchsorted(np.sort(z), z, side="left") / len(z)
            probs.append(t)
        best = np.min(probs, axis=0)
        print(method, best[0], np.mean(best <= best[0]))


if __name__ == "__main__":
    run()
