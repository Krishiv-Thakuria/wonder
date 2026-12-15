"""Fit periods, phases and widths on search dates only. Test on a separate set of quarters."""

from dawnload import Path, np, read, source, sys, time, write
from suncheck import bins, parts, summ, summarize
from sunpredict import select
from sunrise import controls, manifests, series, stars


def refine(a, r):
    # one local step in frequency, approximately half a transit in phase
    # and three chord lengths. No update using trial dates from other quarters.
    step = (1 if r["index"] < 131072 else 2 if r["index"] < 262144 else 4) / 131072.0
    best = None
    for factor in [0.72, 1.0, 1.32]:
        d = min(factor * r["width"], r["p"] / 3.4 - 0.0205)
        for delta in [-0.8, -0.4, 0.0, 0.4, 0.8]:
            p = 1 / (1 / r["p"] + step * delta)
            q = dict(r, p=p, width=d)
            g, _ = parts(a, q, int(q["sign"]))
            u = np.arange(-round(0.4 * d * bins / p), round(0.4 * d * bins / p) + 1)
            x = g[:, :, u % bins]
            v = summ(x)
            j = int(v.argmax())
            if best is not None and best["stat"] >= v[j]:
                continue
            best = dict(
                q,
                e=r["e"] + u[j] * p / bins,
                **summarize(x[:, :, j : j + 1]),
                seed_p=r["p"],
                seed_e=r["e"],
                seed_width=r["width"],
                seed_stat=r["stat"],
            )
    return best


def controls_test():
    pool = manifests()
    targets = stars()
    results = []
    for c in controls():
        k = c["kic"]
        v = pool[k]
        mask = [z for z in targets[k] if z != c]
        train = series([f for i, f in enumerate(v) if i % 3 != 1], mask)
        held = series(v[1::3], mask)
        # Supply stellar density independently of the transit list.
        from sunrise import blind

        seed = blind(train, float(c["rho"]))[0]
        seed.update(summarize(parts(train, seed)[0]))
        q = refine(train, seed)
        dt = np.array([np.median(t) for _, t, _, _ in held])
        p, e = [float(c[x]) for x in ("p", "t")]

        def check(r, held=held, dt=dt, e=e, p=p):
            s = summarize(parts(held, r)[0])
            mids = r["e"] + r["p"] * np.rint((dt - r["e"]) / r["p"])
            return s, 1440 * max(abs((mids - e + p / 2) % p - p / 2))

        before, old = check(seed)
        after, new = check(q)
        results.append(
            {
                "kic": k,
                "name": c["name"],
                "known": p,
                "seed": seed["p"],
                "fit": q["p"],
                "minutes_before": old,
                "minutes_after": new,
                "nq": len(held),
                "score_before": before["stat"],
                "score_after": after["stat"],
                "ppm_before": before["depth"],
                "ppm_after": after["depth"],
            }
        )
        print(
            k,
            c["name"],
            np.round([old, new, before["stat"], after["stat"]], 2),
            flush=True,
        )
    write("dawncontrols.csv", results)


def train(group, watch):
    stem = f"dawn{group:02}_"
    targets = [v for v in source("dawnplan.csv") if int(v["group"]) == group]
    folder = Path(stem + "search")
    folder.mkdir(exist_ok=True)
    catalog = source("dawnmasks.csv")
    while True:
        if not Path(stem + "train.csv").exists():
            if not watch:
                raise FileNotFoundError(stem + "train.csv")
            time.sleep(30)
            continue
        index = read(stem + "index.csv")
        loaded = read(stem + "train.csv")
        expected = {v["kic"] for v in targets}
        missing = 0
        pred = []
        log = []
        for i, v in enumerate(targets):
            k = v["kic"]
            filt = [r for r in index if r["kic"] == k]
            if not filt:
                missing += 1
                continue
            if len(filt) < 9:
                continue
            files = [r for r in loaded if r["kic"] == k]
            assert all(f["sample"] == "train" for f in files)
            if {r["name"] for r in files} != {
                r["name"] for r in filt if r["sample"] == "train"
            }:
                missing += 1
                continue
            path = folder / (k + ".csv")
            if not path.exists():
                masks = [r for r in catalog if r["kic"] == k]
                start = time.monotonic()
                a = series(files, masks)
                trials = select(k, a, masks)
                rows = [refine(a, r) for r in trials]
                assert rows
                write(path, rows)
                print(
                    i,
                    k,
                    len(rows),
                    np.round(
                        [max(v["z"] for v in rows), max(v["stat"] for v in rows)], 2
                    ),
                    round(time.monotonic() - start, 2),
                    flush=True,
                )
            pred += read(path)
            log.append(
                {
                    "kic": k,
                    "train": len(files),
                    "check": len(filt) - len(files),
                    "n": sum(int(r["n"]) for r in files),
                }
            )
        if not missing:
            assert {v["kic"] for v in index} == expected
            write(stem + "pred.csv", pred)
            write(stem + "fields.csv", log)
            print("complete", len(log), len(pred), flush=True)
            break
        if not watch:
            raise RuntimeError(f"Waiting for {missing} fields")
        time.sleep(45)


if __name__ == "__main__":
    if sys.argv[1] == "control":
        controls_test()
    else:
        train(int(sys.argv[1]), "--watch" in sys.argv)
