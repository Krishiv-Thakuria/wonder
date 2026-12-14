"""Test the published K2 predictions on TESS without refitting a clock."""

from collections import defaultdict
from pathlib import Path
from compact109 import collect, cache, read, write, sector, base, load
from k2search import mask, widths
from scan109 import profile, np, median_filter, median_abs_deviation
import sys, requests

tick = 1 / 144
trials = 8192


def download(sample):
    cache.mkdir(exist_ok=True)
    ledger = []
    for row in sample:
        for name in row["tess"].split():
            try:
                h, n = collect(name)
                ledger.append(
                    dict(
                        tic=row["tic"],
                        epic=row["epic"],
                        sector=sector(name),
                        file=name,
                        sha256=h,
                        cadences=n,
                    )
                )
                print(len(ledger), row["epic"], sector(name), n, flush=True)
            except (
                OSError,
                ValueError,
                AssertionError,
                requests.RequestException,
            ) as e:
                print("retry", name, str(e)[:110], flush=True)
        if ledger:
            write("tessepochs.csv", ledger)
    print("retrieved", len(ledger), sum(x["cadences"] for x in ledger))


def extraction(name, row, control=False):
    t, y = load(name)
    if not control:
        good = mask(t, row)
        t, y = t[good], y[good]
    if len(t) < 800:
        return
    diff = y - median_filter(y, size=(181, 1), mode="nearest")
    std = np.maximum(median_abs_deviation(diff, axis=0, scale="normal"), 1.0)
    good = (abs(diff) < 10 * std).all(axis=1)
    if good.sum() < 800:
        return
    return t[good], y[good]


def fold(row, pred, control=False):
    total = np.zeros((len(pred), trials + 1, 3))
    nepoch = np.zeros(len(pred), int)
    positive = np.zeros(len(pred), int)
    largest = np.full((len(pred), 2), -np.inf)
    events = []
    for f in row["tess"].split():
        values = extraction(f, row, control)
        if values is None:
            continue
        t, y = values
        s = sector(f)
        rng = np.random.default_rng(4925109 + s)
        shifts = np.r_[0, rng.uniform(0.0, 27.0, trials)]
        start = np.floor(t[0])
        ts = np.arange(start, t[-1] + tick, tick)
        scores = {
            d: profile(t, y, ts, d) for d in sorted({float(v["width"]) for v in pred})
        }
        for i, r in enumerate(pred):
            p, e, d = [float(r[k]) for k in ("period", "epoch", "width")]
            assert d in widths
            sign = int(r["sign"])
            offset = (e - start + shifts) % p
            used = False
            for j in range(int((ts[-1] - start + tick) / p) + 1):
                indices = np.rint((offset + j * p) / tick).astype(int)
                in_range = indices < len(ts)
                if not in_range.any():
                    continue
                v = sign * scores[d][indices[in_range]]
                total[i, in_range, :2] += v
                valid = (v != 0).any(axis=1)
                total[i, in_range, 2] += valid
                if in_range[0] and valid[0]:
                    used = True
                    positive[i] += int(v[0].min() > 0)
                    largest[i] = np.maximum(largest[i], v[0])
                    events.append(
                        dict(
                            tic=r["tic"],
                            epic=r["epic"],
                            sign=sign,
                            rank=r["rank"],
                            sector=s,
                            btjd=ts[indices[0]],
                            corrected_z=v[0, 0],
                            raw_z=v[0, 1],
                        )
                    )
            nepoch[i] += int(used)
    value = total[:, :, :2] / np.sqrt(np.maximum(1, total[:, :, 2:3]))
    floor = value.min(axis=2)
    rows = []
    for i, r in enumerate(pred):
        n = int(total[i, 0, 2])
        drop = (total[i, 0, :2] - largest[i]).min() / np.sqrt(n - 1) if n > 1 else 0.0
        rows.append(
            dict(
                **r,
                cycles_tess=n,
                sectors=nepoch[i],
                positive=positive[i],
                corrected=value[i, 0, 0],
                raw=value[i, 0, 1],
                lower=floor[i, 0],
                drop=drop,
                own=int((floor[i, 1:] >= floor[i, 0]).sum()),
            )
        )
    return rows, events, floor[:, 1:]


def classify(r, maximum):
    early = int(r["rank"]) == 1
    score = r["lower"]
    first = int((maximum[0].max(axis=0) >= score).sum()) if early else None
    broad = int((maximum[1].max(axis=0) >= score).sum())
    ok = (
        r["cycles_tess"] >= 4
        and r["sectors"] >= 2
        and r["positive"] >= 3
        and r["drop"] >= 2
        and score >= 3
    )
    r.update(
        first_exceed=first,
        all_exceed=broad,
        primary_pass=int(ok and early and (1 + first) / (1 + trials) <= 0.05),
        wide_pass=int(ok and (1 + broad) / (1 + trials) <= 0.05),
    )


def evaluate(sample, forecasts, supplemental=False):
    bystar = defaultdict(list)
    for p in forecasts:
        bystar[p["epic"]].append(p)
    rows = []
    events = []
    maxima = np.full((2, 2, trials), -np.inf)
    for r in sample:
        pred = bystar[r["epic"]]
        if not pred:
            continue
        out, ev, controls = fold(r, pred)
        rows.extend(out)
        events.extend(ev)
        for v, z in zip(out, controls):
            j = int(int(v["sign"]) < 0)
            maxima[1, j] = np.maximum(maxima[1, j], z)
            if int(v["rank"]) == 1:
                maxima[0, j] = np.maximum(maxima[0, j], z)
        print(r["epic"], len(out), max(v["lower"] for v in out), flush=True)
    assert len(rows) == len(forecasts) and np.isfinite(maxima).all()
    if supplemental:
        previous = read("missionmax.csv")
        assert [int(v["trial"]) for v in previous] == list(range(1, trials + 1))
        original = np.array(
            [
                [float(v[k]) for v in previous]
                for k in ("first_dip", "first_rise", "all_dip", "all_rise")
            ]
        ).reshape(2, 2, trials)
        maxima = np.maximum(maxima, original)
    for r in rows:
        classify(r, maxima)
        if supplemental:
            # No primary-list allowance for the new search. Compete with both full lists.
            r.pop("primary_pass")
            r.pop("first_exceed")
    rows.sort(key=lambda r: -r["lower"])
    prefix = "extra" if supplemental else "mission"
    write(prefix + "test.csv", rows)
    write(prefix + "events.csv", events)
    write(
        prefix + "max.csv",
        [
            dict(trial=j + 1, first_dip=a, first_rise=b, all_dip=c, all_rise=d)
            for j, (a, b, c, d) in enumerate(maxima.reshape(4, trials).T)
        ],
    )
    print(
        "passes",
        sum(v["primary_pass"] for v in rows) if not supplemental else "n/a",
        sum(v["wide_pass"] for v in rows),
    )


def control_test(sample):
    known = {r["epic"]: r for r in read(base / "controlsk2.csv")}
    results = []
    for row in sample:
        if row["epic"] not in known:
            continue
        r = known[row["epic"]]
        out, _, _ = fold(row, [dict(**r, sign=1, rank=1)], True)
        results.extend(out)
    write("missionknown.csv", results)


if __name__ == "__main__":
    sample = read(base / "twohosts.csv")
    fixed = read(base / "k2predictions.csv")
    if "--fetch" in sys.argv:
        download(sample)
    elif "--controls" in sys.argv:
        control_test(sample)
    elif "--extra" in sys.argv:
        evaluate(sample, read(base / "driftforecast.csv"), True)
    else:
        evaluate(sample, fixed)
