"""Search for circumbinary dips in detached TESS-EB pairs on two mass grids."""

from pairlist import Path, sys, np, write, rows, systems, time
from twinclean import raw, eclipses, prepare
from twinscan import fold, peaks, binning
from twinjudge import compare


def geometry(row, obs):
    # Binary separation = 1. Physical masses cannot be determined from these widths.
    # The auxiliary separation merely lets twin's masking rule use the same units.
    p = row["p"]
    sep = 4.2083 * (p * p) ** (1 / 3)
    r = 0.5 * sep * np.sin(np.pi * row["width"])
    g, events = eclipses(dict(**row, ma=0.5, mb=0.5, ra=r, rb=r), obs)
    g.update(ab=1.0, chord=0.4 * np.sin(np.pi * row["width"]))
    q = (row["secondary"] / row["primary"]) ** 0.25
    g["proxy"] = q / (1 + q)
    return g, events


def periods(g):
    # Require enough phase cells to resolve the projected chord and keep the
    # C++ array within bounds. Period step gives less than 0.48 chord durations
    # of drift over the training baseline.
    lo = max(5.0, 4.08 * g["pb"])
    hi = min(96.0, g["pb"] * (9800 * g["chord"] / (5 * np.pi * g["ab"])) ** 1.5)
    rate = g["chord"] * g["pb"] ** (2 / 3) / (np.pi * g["ab"])
    return (
        np.arange(
            lo ** (-1 / 3), hi ** (-1 / 3), -0.48 * rate / (3 * max(350, g["span"]))
        )
        ** -3
    )


def model(g, kind):
    return dict(g, ratio=g["proxy"] if kind == "proxy" else 0.5)


def prepare_one(r):
    obs = raw(r, "train")
    if len(obs) < 2:
        return "coverage"
    try:
        g, times = geometry(r, obs)
    except (AssertionError, ValueError, np.linalg.LinAlgError):
        return "clock"
    if g["maxmin"] > 30 or abs(g["phase"] - 0.5) > 0.015 or g["mask"] > 0.136:
        return "eclipses"
    use, meta = prepare(r, g, obs)
    if len(use) < 2 or len(binning(use)[0]) < 1000:
        return "clean"
    if not all(np.isfinite(z).all() and sd.min() > 0 for _, _, z, sd in use):
        return "scale"
    return use, meta, g, times


def train(b, partial=False):
    results = []
    stats = []
    stars = []
    times = []
    flags = []
    forecasts = []
    path = Path("pairlog")
    path.mkdir(exist_ok=True)
    for r in systems(b):
        k = r["tic"]
        if partial and not all(
            (Path("compact109") / (s + ".npz")).exists() for s in r["train"].split()
        ):
            continue
        done = prepare_one(r)
        if isinstance(done, str):
            print(k, done, flush=True)
            flags.append(dict(tic=k, status=done))
            continue
        use, info, g, clock = done
        grid = periods(g)
        assert 0 < len(grid) <= 500000 and max(grid) < 97 and min(grid) > 4
        print(
            k,
            len(use),
            len(grid),
            round(g["mask"], 4),
            round(g["proxy"], 3),
            round(g["maxmin"], 2),
            flush=True,
        )
        for kind, way in [
            ("equal", 1),
            ("equal", -1),
            ("proxy", 1),
            ("proxy", -1),
            ("fixed", 0),
        ]:
            v = model(g, kind)
            checkpoint = path / f"{k}_{kind}_{way}.csv"
            start = time.monotonic()
            if not checkpoint.is_file():
                best = peaks(v, way, grid, fold(use, v, way, grid))
                assert len(best) == 16
                write(checkpoint, best)
            chosen = rows(checkpoint)
            assert len(chosen) == 16
            for item in chosen:
                assert item["tic"] == k and int(item["trials"]) == len(grid)
                forecasts.append(dict(kind=kind, **item))
                score, ev, z = compare(use, v, item, None)
                results.append(dict(kind=kind, **score))
            print(
                " ",
                kind,
                way,
                round(time.monotonic() - start, 1),
                *[
                    round(max(d["score"] for d in results[-16:] if d["sign"] == j), 2)
                    for j in [1, -1]
                ],
                flush=True,
            )
        flags.append(dict(tic=k, status="ok"))
        stars.append(g)
        stats.extend(info)
        times.extend(clock)
    if partial:
        return
    assert len(forecasts) == 80 * len(stars) > 0
    for name, data in [
        ("pairflag", flags),
        ("pairstar", stars),
        ("pairclean", stats),
        ("pairtime", times),
        ("pairpred", forecasts),
        ("pairscore", results),
    ]:
        write(f"{name}{b}.csv", data)


if __name__ == "__main__":
    train(int(sys.argv[1]), "--partial" in sys.argv)
