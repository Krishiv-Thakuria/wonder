"""Evaluate the previously recorded clocks on CHEOPS visits with conditional visit shifts."""

from cheopsfetch import latest, base, read, write, file, Path, hashlib
from cheopsfit import prepare, fit, sample, standard, np
from collections import defaultdict
import sys

N = 8192


def shifts(key):
    seed = int(hashlib.sha256(("wonder-ch1 " + key).encode()).hexdigest()[:16], 16)
    return np.random.default_rng(seed).uniform(size=N)


def matched(r, a, b):
    p, e = float(r["period"]), float(r["epoch"])
    for i in range(int(np.ceil((a - e) / p)), 1 + int(np.floor((b - e) / p))):
        yield i, e + p * i


def unique(items):
    visits = set()
    cycles = set()
    kept = []
    ordered = sorted(
        items,
        key=lambda v: (
            -min(v["left"], v["center"], v["right"]),
            v["file_key"],
            v["cycle"],
        ),
    )
    for r in ordered:
        if r["file_key"] in visits or r["cycle"] in cycles:
            continue
        visits.add(r["file_key"])
        cycles.add(r["cycle"])
        kept.append(r)
    return sorted(kept, key=lambda r: r["mid"])


def score(r, events, grids):
    n = len(events)
    z = np.array([[v["z1"], v["z2"]] for v in events]).reshape(-1, 2)
    sims = np.zeros((N, 2))
    positive = int(sum(z.min(1) > 0))
    for v in events:
        key = v["file_key"]
        sam = grids[v["grid"]]
        draw = np.floor(len(sam) * shifts(key)).astype(int)
        sims += sam[draw] * int(r["sign"])
    norm = np.sqrt(max(1, n))
    both = z.sum(0) / norm
    weak = both.min()
    drop = (z.sum(0) - z.max(0)).min() / np.sqrt(n - 1) if n >= 2 else 0
    # Only trials that can possibly meet the three-visit gate enter the maxima.
    null = sims.min(1) / norm
    return dict(
        **r,
        usable=n,
        positive=positive,
        line=both[0],
        roll=both[1],
        weak=weak,
        drop=drop,
        own=int(sum(null >= weak)),
    ), null


def decide(r, largest):
    n = int(sum(largest >= r["weak"]))
    basic = r["positive"] >= 3 and r["weak"] >= 3.5 and r["drop"] >= 2
    return dict(r, higher=n, basic=int(basic), passed=int(basic and n <= 408))


def run():
    clocks = [v for v in read(base / "cheopsplan.csv") if int(v["centers"]) >= 3]
    assert len(clocks) == 41
    masks = {r["tic"]: r for r in read(base / "cheopsmasks.csv")}
    visits = latest()
    by = defaultdict(list)
    for v in clocks:
        by[v["tic"]].append(v)
    reports = defaultdict(list)
    grids = {}
    table = []
    missing = []
    for v in visits:
        k = v["tic"]
        key = v["file_key"]
        if not file(v).exists():
            missing.append(key)
            continue
        with np.load(file(v)) as h:
            a = h["a"]
        data = prepare(a, masks[k])
        pool = {}
        low = float(v["bjd_start"]) - 2457000
        high = float(v["bjd_end"]) - 2457000
        for r in by[k]:
            d = float(r["width"])
            for cycle, u in matched(r, low, high):
                local = fit(data, u, d)
                if local is None:
                    continue
                if d not in pool:
                    plan = sample(data, d)
                    if plan is None:
                        pool[d] = None
                    else:
                        label = "g" + str(len(grids))
                        grid, med, sd = plan
                        pool[d] = label, grid, med, sd
                        grids[label] = standard(grid[:, [4, 6]], med, sd)
                        for row in grid:
                            table.append(
                                dict(
                                    grid=label,
                                    tick=int(row[0]),
                                    line=row[4],
                                    line_err=row[5],
                                    roll=row[6],
                                    roll_err=row[7],
                                )
                            )
                if pool[d] is None:
                    continue
                label, grid, med, sd = pool[d]
                l, c, h, x, ex, y, ey = local
                z = standard(np.array([x, y]), med, sd) * int(r["sign"])
                reports[r["id"]].append(
                    dict(
                        id=r["id"],
                        file_key=key,
                        cycle=cycle,
                        mid=u,
                        left=int(l),
                        center=int(c),
                        right=int(h),
                        line=x,
                        line_err=ex,
                        roll=y,
                        roll_err=ey,
                        grid=label,
                        alternatives=len(grid),
                        z1=z[0],
                        z2=z[1],
                    )
                )
    print("visits read", len(visits) - len(missing), "missing", len(missing))
    if missing and "--partial" not in sys.argv and "--allow-missing" not in sys.argv:
        raise ValueError(missing)
    metrics = []
    events = []
    peak = np.full(N, -np.inf)
    for r in clocks:
        kept = unique(reports[r["id"]])
        ev, z = score(r, kept, grids)
        metrics.append(ev)
        events += kept
        if len(kept) >= 3:
            peak = np.maximum(peak, z)
    results = [decide(r, peak) for r in metrics]
    for sign in ["1", "-1"]:
        group = sorted(
            (v for v in results if v["sign"] == sign and v["usable"] >= 3),
            key=lambda v: -v["weak"],
        )
        print(
            sign,
            "eligible",
            len(group),
            "pass",
            sum(v["passed"] for v in group),
            [
                (v["id"], v["usable"], round(v["weak"], 2), v["higher"])
                for v in group[:4]
            ],
        )
    if "--partial" in sys.argv:
        return
    write("cheopstest.csv", results)
    if events:
        write("cheopsevents.csv", events)
    if table:
        import gzip

        write("cheopsgrid.csv", table)
        Path("cheopsgrid.csv.gz").write_bytes(
            gzip.compress(Path("cheopsgrid.csv").read_bytes(), mtime=0)
        )
    write("cheopsmax.csv", [dict(draw=i + 1, maximum=x) for i, x in enumerate(peak)])


if __name__ == "__main__":
    run()
