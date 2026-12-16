"""Match the two Planet Hunters clocks in TIC 293954660 and remove the second one."""

from paircheck import (
    systems,
    param,
    ident,
    raw,
    prepare,
    model,
    compare,
    np,
    write,
    sys,
)
from twinclean import centered
from astropy.timeseries import BoxLeastSquares

tic = "293954660"


def fit_clock(data):
    t = np.concatenate([a[1] for a in data])
    z = np.concatenate([a[2] for a in data])
    o = BoxLeastSquares(t, z[:, 1]).power(
        np.arange(4.88, 4.93, 0.00002),
        np.array([0.045, 0.075, 0.115, 0.15]),
        oversample=5,
    )
    j = np.argmax(o.power)
    p = o.period[j]
    e = o.transit_time[j]
    e += round((1739.73 - e) / p) * p
    h = o.duration[j]
    clock = dict(tic=tic, p=p, e=e, hours=24 * h, depth=o.depth[j])
    return clock


def folded(data, clock):
    p, e = clock["p"], clock["e"]
    edges = np.arange(-0.165, 0.1651, 0.010)
    t = np.concatenate([a[1] for a in data])
    z = np.concatenate([a[2] for a in data])
    dt = p * centered((t - e) / p)
    rows = []
    for l, r in zip(edges[:-1], edges[1:]):
        q = z[(dt >= l) & (dt < r)]
        a, b = np.median(q, axis=0) if len(q) else [np.nan, np.nan]
        rows.append(dict(offset=0.5 * (l + r), n=len(q), pdc=a, sap=b))
    return rows


def run(held):
    item = next(v for v in systems(7) if v["tic"] == tic)
    stars, forecasts, old = param(7)
    g = stars[tic]
    a, _ = prepare(item, g, raw(item, "train"))
    ep = fit_clock(a)
    p, e = ep["p"], ep["e"]
    ep.update(binary=g["pb"], epoch=g["ep"])
    print(ep, flush=True)
    template = folded(a, ep)
    if not held:
        write("pair293clock.csv", [ep])
        write("pair293template.csv", template)
    tag = "test" if held else "train"
    obs = raw(item, tag)
    data, _ = prepare(item, g, obs)
    if held:
        write("pair293check.csv", folded(data, ep))
    x = np.array([r["offset"] for r in template])
    y = np.array([[r["pdc"], r["sap"]] for r in template])
    assert np.isfinite(y).all()

    def adjust(t):
        return np.column_stack(
            [
                np.interp(p * centered((t - e) / p), x, q, left=0.0, right=0.0)
                for q in y.T
            ]
        )

    cleaned, _ = prepare(item, g, [(s, t, y - adjust(t)) for s, t, y in obs])
    cut = [
        (s, t[u], z[u], sd)
        for s, t, z, sd in data
        if (u := abs(p * centered((t - e) / p)) > 0.15).any()
    ]
    out = []
    for r in forecasts:
        if r["tic"] != tic:
            continue
        scores = [
            compare(seq, model(g, r["kind"]), r, None)[0]
            for seq in (data, cleaned, cut)
        ]
        if not held:
            np.testing.assert_allclose(
                scores[0]["score"], float(old[ident(r)]["score"]), atol=0.001
            )
        out.append(
            dict(
                kind=r["kind"],
                way=r["way"],
                sign=r["sign"],
                rank=r["rank"],
                p=r["p"],
                e=r["e"],
                ratio=float(r["p"]) / p,
                before=scores[0]["score"],
                after=scores[1]["score"],
                cut=scores[2]["score"],
                cycles=scores[0]["cycles"],
                kept=scores[2]["cycles"],
            )
        )
    for r in sorted(out, key=lambda q: -q["before"])[:5]:
        print(
            r["kind"],
            r["rank"],
            np.round(
                [r[x] for x in ["ratio", "before", "after", "cut", "cycles", "kept"]], 3
            ),
            flush=True,
        )
    write("pair293" + tag + ".csv", out)


if __name__ == "__main__":
    run("--held" in sys.argv)
