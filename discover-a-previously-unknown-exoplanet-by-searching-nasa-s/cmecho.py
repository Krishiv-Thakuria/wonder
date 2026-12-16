"""Apply the shorter-wave test from the passing brightening to CM Dra."""

from twinwave import fit, np, LombScargle, minimize_scalar, write
from cmwindow import leader, p, e, pb, ep, source, load
from cmjudge import windows, evaluate, phase_clean
from cmclean import clean
from cmreserve import score
from cmdra import collect, cache


def run():
    obs = source("cmdra_test.csv")
    obs.append(next(r for r in source("cmdra_files.csv") if r["sector"] == "56"))
    trajectory = next(
        r for r in source("cmshape.csv") if r["key"] == "sap" and r["way"] == "1"
    )
    events = [
        r
        for r in source("cmforecast.csv")
        if r["key"] == "sap" and r["way"] == "1" and r["cycle"] == "19"
    ]
    assert len(events) == 2
    group = {}
    out = []
    held = []
    cache.mkdir(exist_ok=True)
    for r in obs:
        s = int(r["sector"])
        sha, n = collect(r["name"])
        if "sha" in r:
            assert r["sha"] == sha
        t, y = load(r["name"])
        use = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.056
        if s == 56:
            for q in events:
                use &= abs(t - float(q["peak"])) > 0.18
        else:
            a = t[np.array(list(windows(t, p, e, -1))).any(0)]
            use &= np.searchsorted(a, t - 0.15) == np.searchsorted(a, t + 0.15)
        # Frequency of most prominent wave in the aperture outside these windows.
        grid = np.arange(0.28, 15.0, 0.001)
        ls = LombScargle(t[use], y[use, 1])
        f = grid[ls.power(grid).argmax()]
        opt = minimize_scalar(
            lambda z: -ls.power(z), bounds=(f - 0.005, f + 0.005), method="bounded"
        )
        strongest = 1 / opt.x
        for tag, period, h in [
            ("observed", p / 22, 0),
            ("sine", p / 22, 1),
            ("two", p / 22, 2),
            ("binary", pb, 2),
            ("free", strongest, 1),
            ("six", p / 22, 6),
            ("twelve", p / 22, 12),
        ]:
            if h:
                w, amp, scale = fit(t, y, period, use, h)
                v = y - w
            else:
                amp = [0.0, 0.0]
                scale = 1.0
                v = y
            out.append(
                dict(
                    sector=s,
                    model=tag,
                    T=period,
                    h=h,
                    ratio=p / period,
                    power=-opt.fun,
                    periodogram=strongest,
                    amplitude=amp[1],
                    scatter_ratio=scale,
                    n=use.sum(),
                )
            )
            if s == 56:
                for event in events:
                    for j, kind in enumerate(["pdc", "sap"]):
                        val, _ = score(
                            t,
                            v[:, j],
                            trajectory,
                            0,
                            float(event["peak"]),
                            int(event["star"]),
                            kind,
                        )
                        held.append(dict(model=tag, **val))
            else:
                u, z, sd, _, _ = clean(t, v)
                group.setdefault(tag, []).append((s, u, z, sd))
    table = []
    for tag, a in group.items():
        q, ev, _ = evaluate(phase_clean(a), leader, 0.0)
        hit = sum(v["pdc"] > 0 and v["sap"] > 0 for v in ev)
        vals = [v for v in held if v["model"] == tag and v["key"] == "sap"]
        table.append(dict(model=tag, hit=hit, total=len(ev), **q))
        print(
            tag,
            hit,
            len(ev),
            round(q["score"], 2),
            round(q["omit"], 2),
            [round(v["depth"]) for v in vals],
            round(min(v["gain"] for v in vals), 2),
        )
        if tag == "observed":
            assert abs(q["score"] - 14.31) < 0.01
    write("cmecho.csv", table)
    write("cmechosectors.csv", out)
    write("cmecho56.csv", held)


if __name__ == "__main__":
    run()
