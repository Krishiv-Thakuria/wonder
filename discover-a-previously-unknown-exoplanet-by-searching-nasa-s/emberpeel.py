"""Can rapid waves fitted outside all passing windows predict the apparent transits?"""

from emberharmonic import (
    training,
    models,
    measure,
    read,
    write,
    control,
    retrieve,
    base,
    np,
)
from emberbridge import bridge, checks
from pathlib import Path


def load(n):
    return read(Path(n) if Path(n).exists() else base / n)


def fields():
    forecasts = {
        (r["tic"], r["rank"], r["sign"]): r for r in load("emberlocked_medium.csv")
    }
    held = load("embertest_medium.csv")
    for tic in ["101014997", "153708460", "58285090"]:
        test = [r for r in held if r["tic"] == tic and r["repeat"] == "1"]
        train = [forecasts[tic, r["rank"], r["sign"]] for r in test]
        yield tic, train[0]["file"], test[0]["file"], train, test
    r = load("embercontrol.csv")[0]
    yield "267574918", control, checks[0], [r], None


def run():
    records = []
    waves = []
    for tic, search, comparison, train, test in fields():
        t0, y0, _, sha0 = retrieve(search)
        t1, y1, _, sha1 = retrieve(comparison)
        if test is not None:
            assert all(r["sha"] == sha1 for r in test)
            assert all(r["sha"] == sha0 for r in train)
        else:
            test = [bridge(r, t1, y1, np.ptp(t0))[0] for r in train]
        predicted = [
            dict(
                rank=r["rank"],
                period=r["earlier_p"],
                duration=r["width"],
                epoch=r["epoch"],
                sign=r["sign"],
                n=r["n"],
                score=r["stat"],
            )
            for r in test
        ]
        for phase, t, y, f, sha, rows in [
            ("search", t0, y0, search, sha0, train),
            ("earlier", t1, y1, comparison, sha1, predicted),
        ]:
            good = training(t, rows)
            v = measure(t, y, rows)[:, 0]
            np.testing.assert_allclose(v, [float(r["score"]) for r in rows], atol=1e-5)
            assert good.mean() > 0.20
            table = [
                dict(
                    tic=tic,
                    stage=phase,
                    sign=r["sign"],
                    rank=r["rank"],
                    period=r["period"],
                    initial=s,
                )
                for r, s in zip(rows, v)
            ]
            for modes, fit in models(t, y, good):
                w = modes[-1]
                waves.append(dict(tic=tic, stage=phase, file=f, sha=sha, **w))
                if w["index"] in [1, 4, 8]:
                    after = measure(t, y - fit, rows)[:, 0]
                    for r, a in zip(table, after):
                        r["wave" + str(w["index"])] = a
            records += table
            print(
                tic,
                phase,
                len(rows),
                round(good.mean(), 3),
                round(modes[0]["seconds"], 3),
                np.round([min(v), max(v), min(after), max(after)], 2),
                flush=True,
            )
    write("emberpeel.csv", records)
    write("emberpeelmodes.csv", waves)


if __name__ == "__main__":
    run()
