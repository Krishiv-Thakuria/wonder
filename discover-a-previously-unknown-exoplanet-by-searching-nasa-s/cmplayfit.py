"""Refit one physical trajectory in each resampled observation sequence."""

from cmhide import np, losses, source, data, sample, array, write, statekeys, loss
from cmshape import fit, objective, param
from cmrace import dates
from contextlib import redirect_stdout
from pathlib import Path
import sys, io, time


def bank(d):
    donor = {}
    allfit = next(
        v
        for v in source("cmquiet_sap6.csv")
        if v["group"] == "plane" and v["omit"] == "none"
    )
    old = source("cmreplay.csv")
    for s in dates:
        a = d[d[:, 4] == s]
        t, x, y, sig, sector, j, g = a.T
        ts = (t[:, None] + np.arange(-3, 4) * 2 / 7 / 1440).ravel()

        def make(r):
            return (
                losses(ts, array(r, statekeys), float(r["earth"]))
                .sum(0)
                .reshape(len(t), 7)
                .mean(1)
            )

        actual = make(allfit)
        omit = next(
            v
            for v in source("cmquiet_sap6.csv")
            if v["group"] == "plane" and v["omit"] == str(s)
        )
        samples = []
        records = []

        def add(n, mask, v, sd):
            q = a[mask].copy()
            q[:, 2] = v - actual[mask]
            q[:, 3] = sd
            samples.append((n, q))

        sample({"sap6": make(omit)}, records, t, x, j.astype(int), s, add)
        previous = [
            r
            for r in old
            if r["mode"] == "sap6"
            and int(r["visit"]) == s
            and int(r["sector"]) == s
            and int(r["shift"])
        ]
        assert len(samples) == len(records) == len(previous)
        for rec, prior in zip(records, previous):
            assert (
                rec["shift"] == int(prior["shift"])
                and abs(rec["injected"] - float(prior["injected"])) < 0.001
            )
        donor[s] = samples
    print("controls", sum(map(len, donor.values())), flush=True)
    return donor


def replay(d, iteration, shifts):
    result = []
    for s in dates:
        omitted = d[:, 4] == s
        q = d[omitted]
        obj, model, base = objective(q, 1, sub=7)
        trials = []
        with redirect_stdout(io.StringIO()):
            for delay in (0.0, 45.0):
                x = np.array([0.0, -delay / 31, 0.0, 0.0, 0.0, 0.0, 1.45])
                sol, gain, it = fit(
                    d[~omitted], 1, x, keep=np.array([0, 1, 6]), nfev=42
                )
                trials.append((gain, sol, it, delay))
        train, sol, it, delay = max(trials, key=lambda t: t[0])
        z = (loss(base) - loss(obj(sol))).sum()
        result.append(
            dict(
                run=iteration,
                sector=s,
                shift=shifts[s],
                n=len(q),
                gain=z,
                train=train,
                seed=delay,
                nfev=it,
                dt=sol[0],
                dp=sol[1],
                earth=sol[6],
            )
        )
    return result


def main(limit):
    d = data("sap", 6)
    cache = Path("cmrelearn")
    cache.mkdir(exist_ok=True)
    donor = bank(d)
    for i in range(limit + 1):
        file = cache / f"{i:04}.csv"
        if file.exists():
            rows = source(file.name if file.parent == Path(".") else str(file))
            assert len(rows) == 17 and all(int(r["run"]) == i for r in rows)
            continue
        tic = time.monotonic()
        if not i:
            result = replay(d, 0, dict.fromkeys(dates, 0))
            old = source("cmquiet_sap6.csv")
            for r in result:
                truth = next(
                    v
                    for v in old
                    if v["group"] == "plane" and v["omit"] == str(r["sector"])
                )
                assert abs(r["gain"] - float(truth["test"])) < 0.01
        else:
            rng = np.random.default_rng([i, 850421])
            mock = {s: donor[s][rng.integers(len(donor[s]))] for s in dates}
            series = np.vstack([mock[s][1] for s in dates])
            result = replay(series, i, {s: mock[s][0] for s in dates})
        z = np.sort([v["gain"] for v in result])
        tmp = file.with_suffix(".tmp")
        write(str(tmp), result)
        tmp.replace(file)
        print(
            i,
            "gains",
            np.round([z[0], z[1], z.sum()], 2),
            "seconds",
            round(time.monotonic() - tic, 1),
            flush=True,
        )
    summary(limit)


def summary(limit):
    out = []
    table = []
    for i in range(limit + 1):
        rows = source(f"cmrelearn/{i:04}.csv")
        assert len(rows) == 17 and [int(v["sector"]) for v in rows] == dates
        table.extend(rows)
        scores = np.sort([float(r["gain"]) for r in rows])
        out.append(
            dict(
                run=i,
                worst=scores[0],
                second=scores[1],
                sum2=scores[:2].sum(),
                total=scores.sum(),
                positive=(scores > 0).sum(),
                maxed=sum(int(v["nfev"]) == 42 for v in rows),
            )
        )
    write("cmplayfit.csv", out)
    write("cmplayparts.csv", table)
    t = out[0]
    for k in ["worst", "second", "sum2", "total", "positive"]:
        print(
            k,
            t[k],
            sum(r[k] <= t[k] for r in out[1:]),
            np.median([r[k] for r in out[1:]]),
        )
    print(
        "joint",
        sum(r["worst"] <= t["worst"] and r["second"] <= t["second"] for r in out[1:]),
        "of",
        limit,
    )


if __name__ == "__main__":
    main(int(sys.argv[1]))
