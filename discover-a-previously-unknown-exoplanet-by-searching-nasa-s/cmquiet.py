"""Retrospective prediction with constrained initial states around CM Dra."""

from cmjoint import (
    np,
    data,
    objective,
    loss,
    fit,
    write,
    initial,
    param,
    statekeys,
    sys,
)


def run(key, ref):
    d = data(key, ref)
    sectors = sorted(set(d[:, 4].astype(int)))
    skips = [
        [],
        [26],
        [16],
        [56],
        [24, 25, 26],
        [16, 24, 25, 26],
        [76, 78, 79, 82, 83, 84, 85, 86],
        [52, 56, 57, 58, 59],
    ]
    skips.extend([s] for s in sectors if [s] not in skips)
    out = []
    parts = []
    for skip in skips:
        tag = "-".join(map(str, skip)) if skip else "none"
        leave = np.isin(d[:, 4], skip)
        q = d[leave] if skip else d
        obj, model, base = objective(q, 1, sub=7)
        for group, keep in [
            ("plane", [0, 1, 6]),
            ("tilt", [0, 1, 4, 5, 6]),
            ("radial", [0, 1, 2, 6]),
        ]:
            trials = []
            for delay in [0.0, 45.0]:
                start = np.array([0.0, -delay / 31, 0.0, 0.0, 0.0, 0.0, 1.45])
                if group == "tilt":
                    start[4:6] = [-0.35, 0.4]
                if group == "radial":
                    start[2] = -0.015
                pars, gain, nfev = fit(
                    d[~leave], 1, start, keep=np.array(keep), nfev=42
                )
                trials.append((gain, pars, nfev, delay))
            gain, pars, nfev, delay = max(trials, key=lambda t: t[0])
            change = loss(base) - loss(obj(pars))
            out.append(
                dict(
                    key=key,
                    ref=ref,
                    omit=tag,
                    group=group,
                    seed=delay,
                    train=gain,
                    nfev=nfev,
                    test=change.sum(),
                    **dict(zip(param, pars)),
                    **dict(zip(statekeys, initial(1, pars[:6]))),
                )
            )
            for j in np.unique(q[:, -1]):
                parts.append(
                    dict(
                        key=key,
                        ref=ref,
                        omit=tag,
                        group=group,
                        sector=int(j) // 2,
                        block=int(j) % 2,
                        gain=change[q[:, -1] == j].sum(),
                    )
                )
            print(
                "check",
                key,
                ref,
                tag,
                group,
                round(gain, 2),
                round(change.sum(), 2),
                flush=True,
            )
        write(f"cmquiet_{key}{ref}.csv", out)
        write(f"cmquietparts_{key}{ref}.csv", parts)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
