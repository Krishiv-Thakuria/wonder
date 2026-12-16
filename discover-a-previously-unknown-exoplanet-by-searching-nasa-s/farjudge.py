"""Check fixed long-period forecasts using conditional circular shifts in each quarter."""

from farsearch import (
    np,
    exposure,
    events,
    score,
    write,
    base,
    read,
    bank,
    group_data,
    defaultdict,
    Path,
    sys,
)
from raycross import sources
from dawnload import source

draws = 131072
penalty = 317 * 8


def evaluate(r, d):
    k, p, e, w, sgn = (
        int(r["kic"]),
        float(r["p"]),
        float(r["e"]),
        int(r["w"]),
        int(r["sign"]),
    )
    ev = events(d, p, e, w)
    groups = defaultdict(list)
    detail = []
    for q, t, v in ev:
        a, z = d[q]
        i = round((t - a) / exposure)
        np.testing.assert_array_equal(z[w][i], v)
        groups[q].append(i)
        detail.append(
            dict(
                kic=k,
                sign=sgn,
                rank=r["rank"],
                q=q,
                t=t,
                zc=v[0],
                za=v[1],
                pdc=v[2],
                sap=v[3],
            )
        )
    n = len(ev)
    positive = sum((sgn * v[:2]).min() > 0 for _, _, v in ev)
    enough = n >= 2 and len(groups) >= 2
    value = float(score(np.array([v for _, _, v in ev]), sgn)) if n else -1.0e6
    ge = draws
    if enough and value >= 3.0:
        rng = np.random.default_rng([k, w, sgn + 1, int(r["rank"]), 405131])
        banked = []
        for q, ids in groups.items():
            z = d[q][1][w][:, :2]
            ii = (np.arange(len(z))[None, :] + np.array(ids)[:, None]) % len(z)
            ok = z[ii].any(axis=2).all(axis=0)
            assert ok[0]
            pick = rng.choice(np.flatnonzero(ok), draws, replace=True)
            selected = z[ii[:, np.r_[0, pick]]]
            banked.append(selected.transpose(0, 2, 1))
        scores = score(np.concatenate(banked, axis=0), sgn)
        assert abs(scores[0] - value) < 1.0e-7
        ge = int((scores[1:] >= scores[0] - 1.0e-9).sum())
    tail = (1 + ge) / (draws + 1)
    cut = (
        float(r["training"]) >= 4.5
        and float(r["positive"]) >= 0.65 * int(r["n"])
        and int(r["quarters"]) >= 2
    )
    ok = (
        enough
        and cut
        and positive >= 0.65 * n
        and value >= 4.25
        and penalty * tail <= 0.05
    )
    return dict(
        **r,
        trainpass=int(cut),
        held_n=n,
        held_q=len(groups),
        held_positive=positive,
        held=value,
        ge=ge,
        tail=tail,
        adjust=min(1.0, penalty * tail),
        passed=int(ok),
    ), detail


def matches(v, cat):
    k = v["kic"]
    p, e, w = float(v["p"]), float(v["e"]), int(v["w"]) * exposure
    cover = []
    result = []
    for label, period, epoch, dur in cat[k]:
        if not period or period <= 0:
            continue
        dp = abs(period / p - 1)
        count = 0
        total = 0
        if epoch is not None and dur and np.isfinite(epoch + dur + period):
            times = e + p * np.arange(
                np.ceil((130 - e) / p), np.floor((1600 - e) / p) + 1
            )
            count = int(
                (
                    abs((times - epoch + period / 2) % period - period / 2)
                    < 0.5 * (w + dur + exposure)
                ).sum()
            )
            total = len(times)
        if dp < 0.002 or count >= 2:
            result.append((label, period, dp, count, total))
    return min(result, key=lambda q: (-q[3], q[2])) if result else ("", "", 1, 0, 0)


def run(b, controls=False):
    a = source(f"farcontrol{b}.csv" if controls else f"farpred{b}.csv")
    table = defaultdict(list)
    for r in a:
        table[r["kic"]].append(r)
    results = []
    traces = []
    cat = sources() if not controls else None
    for k, files, targets in group_data(b, held=True):
        if k not in table:
            continue
        masks = sorted({v.get("koi", "") for v in table[k]})
        for exclude in masks:
            use = [r for r in table[k] if r.get("koi", "") == exclude]
            d = bank(
                files,
                [v for v in targets if v["koi"] != exclude],
                sorted({int(r["w"]) for r in use}),
            )
            for v in use:
                o, event = evaluate(v, d)
                if not controls:
                    label, period, dp, n, m = matches(v, cat)
                    o.update(
                        catalog=label,
                        catperiod=period,
                        delta=dp,
                        overlap=n,
                        all_times=m,
                    )
                    traces.extend(event)
                results.append(o)
                if o["passed"]:
                    print(
                        "pass",
                        k,
                        o["sign"],
                        o["p"],
                        o.get("hit"),
                        o.get("catalog"),
                        flush=True,
                    )
    assert len(results) == len(a)
    name = "farctest" if controls else "farheld"
    if results:
        write(f"{name}{b}.csv", results)
    if traces:
        write(f"fardates{b}.csv", traces)
    print(b, len(a), sum(v["passed"] for v in results), flush=True)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg.isdigit():
            run(int(arg), "--controls" in sys.argv)
