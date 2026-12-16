"""Search TESS red dwarf pairs using two moving transit paths and a fixed reference."""

from twinclean import systems, raw, eclipses, pos, prepare, np, Path, write
from cmscan import binning
import subprocess, sys, time


def grid(g):
    # Limit the loss of phase coherence over the span of the training visits.
    lo = max(4.25, 4.08 * g["pb"])
    hi = 45.0
    coeff = g["chord"] * g["pb"] ** (2 / 3) / (np.pi * g["ab"])
    return (
        np.arange(
            lo ** (-1 / 3), hi ** (-1 / 3), -0.48 * coeff / (3 * max(g["span"], 350))
        )
        ** -3
    )


def fold(a, g, way, periods):
    # Use the same binary format as cmscan, negating direction at this interface.
    noise = np.median([sd.mean() for _, _, _, sd in a])
    t, y, w = binning(a)
    sa, sb = pos(t, g)
    dims = np.array([len(t), len(periods), -way], dtype="i4")
    cfg = np.array([g["pb"], g["ab"], g["chord"], 45.0, 0.0], dtype="f8")
    data = dims.tobytes() + cfg.tobytes()
    data += b"".join(
        np.asarray(v, dtype="f8").tobytes() for v in (t - g["ref"], sa, sb)
    )
    data += (
        (y * (noise / 1000)).astype("f4").tobytes()
        + (w * (noise / 1000) ** 2).astype("f4").tobytes()
        + periods.astype("f8").tobytes()
    )
    z = subprocess.run(["./cmfold"], input=data, stdout=subprocess.PIPE, check=True)
    return np.frombuffer(z.stdout, dtype="f8").reshape((-1, 7))


def peaks(g, way, periods, v):
    out = []
    for sign, j in [(1, 0), (-1, 3)]:
        keep = []
        for i in np.argsort(-v[:, j]):
            p = periods[i]
            if v[i, j] <= 0:
                break
            if any(abs(p / q - 1) < 0.0015 for q in keep):
                continue
            nb = v[i, -1]
            e = g["ref"] + v[i, j + 1] * p / nb
            if e > g["ref"] + p / 2:
                e -= p
            keep.append(p)
            out.append(
                dict(
                    tic=g["tic"],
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
            if len(keep) == 8:
                break
    return out


def run():
    forecasts = []
    stats = []
    stars = []
    subset = set(sys.argv[1:])
    checkpoint = Path("twinlog")
    checkpoint.mkdir(exist_ok=True)
    for r in systems():
        k = r["tic"]
        if subset and k not in subset:
            continue
        try:
            obs = raw(r, "train")
        except AssertionError:
            print(k, "unavailable", flush=True)
            raise
        g, _ = eclipses(r, obs)
        a, meta = prepare(r, g, obs)
        gridp = grid(g)
        print(k, len(obs), len(gridp), len(binning(a)[0]), flush=True)
        assert len(a) >= 2 and g["maxmin"] < 25 and abs(g["phase"] - 0.5) < 0.013
        stars.append(g)
        stats.extend(meta)
        for way in (1, -1, 0):
            fname = checkpoint / f"{k}_{way}.csv"
            t = time.monotonic()
            if not fname.is_file():
                v = fold(a, g, way, gridp)
                top = peaks(g, way, gridp, v)
                write(fname, top)
            from compact109 import read

            top = read(fname)
            assert len(top) == 16
            forecasts.extend(top)
            print(
                k,
                way,
                [
                    (round(float(q["p"]), 5), round(float(q["z"]), 2))
                    for q in top
                    if q["rank"] == "1"
                ],
                round(time.monotonic() - t, 1),
                flush=True,
            )
    if not subset:
        write("twinpred.csv", forecasts)
        write("twinclean.csv", stats)
        write("twinstars.csv", stars)


if __name__ == "__main__":
    run()
