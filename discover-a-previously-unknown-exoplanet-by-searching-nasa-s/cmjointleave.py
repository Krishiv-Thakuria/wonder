"""Leave visits out of the joint CM Dra fit, choosing among starts on retained flux."""

from cmjoint import (
    np,
    source,
    write,
    array,
    param,
    loss,
    objective,
    fit,
    initial,
    data,
    statekeys,
    sys,
)


def run(key, w):
    d = data(key, w)
    row = next(r for r in source("cmshape.csv") if r["key"] == key and r["way"] == "1")
    q = array(row, param)
    out = []
    parts = []
    sectors = sorted(set(d[:, 4].astype(int)))
    sets = [
        [26],
        [16],
        [56],
        [24, 25, 26],
        [16, 24, 25, 26],
        [76, 78, 79, 82, 83, 84, 85, 86],
    ]
    sets.extend([s] for s in sectors if [s] not in sets)
    for skip in sets:
        leave = np.isin(d[:, 4], skip)
        obj, model, base = objective(d[leave], 1, sub=7)
        label = "-".join(map(str, skip))
        trials = []
        for delta in [0.0, 44.0, 65.0]:
            start = q.copy()
            start[1] -= delta / 31
            sol, gain, nfev = fit(d[~leave], 1, start, nfev=52)
            changes = loss(base) - loss(obj(sol))
            trials.append((gain, delta, sol, changes, nfev))
        gain, delta, sol, changes, nfev = max(trials, key=lambda t: t[0])
        print(
            "omit",
            key,
            w,
            label,
            delta,
            round(gain, 1),
            round(changes.sum(), 1),
            flush=True,
        )
        out.append(
            dict(
                key=key,
                ref=w,
                omit=label,
                seed=delta,
                nfev=nfev,
                train=gain,
                test=changes.sum(),
                **dict(zip(param, sol)),
                **dict(zip(statekeys, initial(1, sol[:6]))),
            )
        )
        for group in np.unique(d[leave, -1]):
            parts.append(
                dict(
                    key=key,
                    ref=w,
                    omit=label,
                    sector=int(group) // 2,
                    block=int(group) % 2,
                    gain=changes[d[leave, -1] == group].sum(),
                )
            )
        write(f"cmleave_{key}{w}.csv", out)
        write(f"cmleaveparts_{key}{w}.csv", parts)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
