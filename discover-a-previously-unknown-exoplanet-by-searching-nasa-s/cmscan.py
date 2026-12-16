"""Projected pair search over log period, free planet phase and two directions."""

import subprocess, sys, time
from cmclean import fetch, model, pos, ref, pb, ab, pi, np, write, Path

chord = 0.210


def grid():
    # Unmodeled drift of 0.40 central chord over 1200 days per step.
    coeff = chord * pb ** (2 / 3) / (pi * ab)
    return np.arange(4.1 ** (-1 / 3), 35 ** (-1 / 3), -0.40 * coeff / (3 * 1200)) ** (
        -3
    )


def binning(a):
    rows = []
    for sector, t, y, noise in a:
        # Six-minute bins, clipping both reductions independently.
        k = np.floor((t - t[0]) * 240.0).astype(int)
        n = np.bincount(k)
        ok = n > 0
        u = np.bincount(k, t)[ok] / n[ok]
        sc = noise / 1000
        z = -np.clip(y / noise, -4.0, 4.0).mean(1) / sc.mean()
        rows.append(np.column_stack([u, np.bincount(k, z)[ok], n[ok] / sc.mean() ** 2]))
    return np.vstack(rows).T


def fold(a, way, periods, mode="plain"):
    t, y, w = binning(a)
    sa, sb = pos(t)
    dims = np.array([len(t), len(periods), way], dtype="i4")
    config = np.array([pb, ab, chord, 50.0, 0.0], dtype="f8")
    data = dims.tobytes() + config.tobytes()
    data += b"".join(np.asarray(x, dtype="f8").tobytes() for x in [t - ref, sa, sb])
    data += (
        y.astype("f4").tobytes()
        + w.astype("f4").tobytes()
        + np.asarray(periods, dtype="f8").tobytes()
    )
    q = subprocess.run(["./cmfold"], input=data, stdout=subprocess.PIPE, check=True)
    return np.frombuffer(q.stdout, dtype="f8").reshape((-1, 7))


def peaks(way, periods, v):
    out = []
    for sign, j in [(1, 0), (-1, 3)]:
        keep = []
        for i in np.argsort(-v[:, j]):
            p = periods[i]
            nb = int(v[i, -1])
            if any(abs(p / k - 1) < 0.0012 for k in keep):
                continue
            e = ref + v[i, j + 1] * p / nb
            if e > ref + p / 2:
                e -= p
            keep.append(p)
            out.append(
                dict(
                    way=way,
                    sign=sign,
                    rank=len(keep),
                    p=p,
                    e=e,
                    d=5 * p / nb,
                    z=v[i, j],
                    weight=v[i, j + 2],
                    trials=len(v),
                )
            )
            if len(keep) == 12:
                break
    return out


def run():
    a, stat = fetch("search")
    if "--phase" in sys.argv:
        from cmclean import phase_clean

        a = phase_clean(a)
    write("cmclean.csv", stat)
    periods = grid()
    print(len(periods), len(binning(a)[0]), flush=True)
    for way in [1, -1, 0]:
        start = time.monotonic()
        tag = {1: "pro", -1: "retro", 0: "fixed"}[way]
        path = Path(
            ("cmdra_phase_" if "--phase" in sys.argv else "cmdra_") + tag + ".csv"
        )
        v = fold(a, way, periods)
        r = peaks(way, periods, v)
        write(path, r)
        print(
            tag,
            [(round(x["p"], 6), round(x["z"], 2)) for x in r if x["rank"] <= 2],
            round(time.monotonic() - start, 1),
            flush=True,
        )


if __name__ == "__main__":
    run()
