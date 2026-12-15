"""CHEOPS coverage diagnostics on known ephemerides, with no timing adjustment."""

from cheopsfetch import latest, targets
from cheopstest import (
    read,
    write,
    base,
    file,
    prepare,
    fit,
    matched,
    unique,
    sample,
    standard,
    np,
    defaultdict,
)


def grouped(terms):
    groups = []
    for p in sorted(terms, key=lambda v: float(v.split(",")[0])):
        if not groups or float(p.split(",")[0]) > 1.005 * float(
            groups[-1][0].split(",")[0]
        ):
            groups.append([])
        groups[-1].append(p)
    return groups


def known():
    stars = targets()
    visits = defaultdict(list)
    for v in latest():
        if v["tic"] in stars:
            with np.load(file(v)) as h:
                visits[v["tic"]].append((v, h["a"]))
    results = []
    for r in read(base / "cheopsmasks.csv"):
        k = r["tic"]
        if k not in stars:
            continue
        terms = r["masks"].split("|")
        for group in grouped(terms):
            # Use the latest recorded epoch in each narrow band, ties favor the shortest duration.
            p, e, d = max(
                [tuple(map(float, v.split(","))) for v in group],
                key=lambda row: (row[1], -row[2]),
            )
            clock = dict(tic=k, period=p, epoch=e, width=d / 24, aliases=len(group))
            other = [v for v in terms if v not in group]
            items = []
            for v, a in visits[k]:
                data = prepare(a, dict(masks="|".join(other) or "1e7,1e6,1"))
                for cycle, u in matched(
                    clock,
                    float(v["bjd_start"]) - 2457000,
                    float(v["bjd_end"]) - 2457000,
                ):
                    z = fit(data, u, d / 24)
                    if z is None:
                        continue
                    g = sample(data, d / 24)
                    if g is None:
                        continue
                    l, c, h, x, ex, y, ey = z
                    grid, mu, s = g
                    a1, a2 = standard(np.array([x, y]), mu, s)
                    items.append(
                        dict(
                            **clock,
                            file_key=v["file_key"],
                            mid=u,
                            cycle=cycle,
                            left=int(l),
                            center=int(c),
                            right=int(h),
                            line=x,
                            line_err=ex,
                            roll=y,
                            roll_err=ey,
                            alternatives=len(grid),
                            z1=a1,
                            z2=a2,
                        )
                    )
            items = unique(items)
            results += items
            if items:
                print(
                    "reference",
                    k,
                    round(p, 6),
                    len(items),
                    round(np.median([u["roll"] for u in items]), 2),
                    round(
                        min(sum(v[w] for v in items) for w in ("z1", "z2"))
                        / np.sqrt(len(items)),
                        2,
                    ),
                )
    if results:
        write("cheopsknown.csv", results)


def inject():
    masks = {r["tic"]: r for r in read(base / "cheopsmasks.csv")}
    vmap = {r["file_key"]: r for r in read(base / "cheopsvisits.csv")}
    by = defaultdict(list)
    for v in read("cheopsevents.csv"):
        by[v["id"]].append(v)
    table = []
    for r in read("cheopstest.csv"):
        if r["sign"] != "1" or int(r["usable"]) < 3:
            continue
        d = float(r["width"])
        for delta in [0, 200, 500, 1500]:
            scores = []
            depths = []
            for v in by[r["id"]]:
                u = float(v["mid"])
                with np.load(file(vmap[v["file_key"]])) as h:
                    a = h["a"]
                a[abs(a[:, 0] - u) < d / 2, 1] *= 1 - 1e-6 * delta
                data = prepare(a, masks[r["tic"]])
                _, _, _, x, ex, y, ey = fit(data, u, d)
                _, mu, s = sample(data, d)
                scores.append(standard(np.array([x, y]), mu, s))
                depths.append(y - float(v["roll"]))
            scores = np.array(scores)
            n = len(scores)
            weak = min(scores.sum(0)) / np.sqrt(n)
            positive = int(sum(scores.min(1) > 0))
            omit = min(scores.sum(0) - scores.max(0)) / np.sqrt(n - 1)
            if not delta:
                np.testing.assert_allclose(
                    [weak, positive, omit],
                    [float(r[k]) for k in ("weak", "positive", "drop")],
                )
            table.append(
                dict(
                    id=r["id"],
                    tic=r["tic"],
                    ppm=delta,
                    n=n,
                    median_roll_change=np.median(depths),
                    weak=weak,
                    positive=positive,
                    omit=omit,
                    basic=int(weak >= 3.5 and positive >= 3 and omit >= 2),
                )
            )
    write("cheopsinject.csv", table)
    for delta in sorted(set(v["ppm"] for v in table)):
        a = [v for v in table if v["ppm"] == delta]
        print(
            "added",
            delta,
            "ppm",
            sum(v["basic"] for v in a),
            "of",
            len(a),
            "basic gates",
        )


if __name__ == "__main__":
    known()
    inject()
