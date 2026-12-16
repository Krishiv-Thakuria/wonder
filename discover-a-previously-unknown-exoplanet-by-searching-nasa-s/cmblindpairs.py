"""Build each predicted trajectory from four local events. Score the remaining sectors only."""

from doubletscore import seeds, prepare, measure, evaluate, direct, inputs, np, write
import cmclean as b
import cmfull


def setup():
    g = dict(
        tic="199574208",
        pb=b.pb,
        ep=b.ep,
        phase=0.5,
        mask=0.051 / b.pb,
        ratio=b.ratio[0],
        da=0.80 * b.rad[0] / b.ab,
        db=0.80 * b.rad[1] / b.ab,
    )
    obs = []
    for s in cmfull.sectors:
        if s < 52:
            continue
        t, y, exp, info = cmfull.raw(s)
        obs.append((s, t, y[:, ::-1]))
    return prepare(obs, g), g


def audit(data, g, sign, selection):
    pairs, links = seeds(data, g, sign)
    if not len(links):
        return [], []
    x = measure(data, g, links)
    z = x.copy()
    sectors = [v[0] for v in data]
    for k, link in enumerate(links):
        for i in link[2:]:
            z[k, sectors.index(pairs[int(i)]["sector"])] = 0.0
    full = evaluate(x, sign)[0]
    value, both, weak = evaluate(z, sign)
    out = []
    events = []
    samples = inputs(data, g)
    # Keep every forecast for the global ranking. Include phase-by-phase checks on leaders.
    order = np.argsort(-value, kind="stable")
    for rank, k in enumerate(order, 1):
        p, e, i, j = links[k]
        a, d = pairs[int(i)], pairs[int(j)]
        row = dict(
            selection=selection,
            sign=sign,
            rank=rank,
            p=p,
            e=e,
            score=value[k],
            together=both[k],
            weaker=weak[k],
            all_sectors=full[k],
            n=int(z[k, :, :, 3].sum()),
            visits=int((z[k, :, :, 3].sum(1) >= 5).sum()),
        )
        for label, r in zip(["a", "b"], [a, d]):
            for f in ["sector", "ta", "tb", "velocity", "speed_period", "za", "zb"]:
                row[label + "_" + f] = r[f]
        out.append(row)
        if rank <= 3:
            for h, v in enumerate(samples):
                direct_result = direct(v, g, p, e)
                np.testing.assert_allclose(direct_result, x[k, h], rtol=1e-8, atol=1e-8)
                for star, u in enumerate(direct_result):
                    events.append(
                        dict(
                            selection=selection,
                            sign=sign,
                            rank=rank,
                            p=p,
                            sector=sectors[h],
                            star=star + 1,
                            used_to_predict=int(
                                sectors[h] in [a["sector"], d["sector"]]
                            ),
                            n=int(u[3]),
                            corrected=u[0] / np.sqrt(max(1e-18, u[2])),
                            raw=u[1] / np.sqrt(max(1e-18, u[2])),
                            weight=u[2],
                        )
                    )
    print(
        selection,
        sign,
        len(links),
        sum(value > -900),
        "leaders",
        [
            (round(o["p"], 5), round(o["score"], 2), o["a_sector"], o["b_sector"])
            for o in out[:4]
        ],
        flush=True,
    )
    return out, events


if __name__ == "__main__":
    data, g = setup()
    out = []
    events = []
    for subset, label in [(data, "all"), ([r for r in data if r[0] >= 76], "2024")]:
        for sign in [1, -1]:
            r, t = audit(subset, g, sign, label)
            out.extend(r)
            events.extend(t)
    write("cmblindpairs.csv", out)
    write("cmblindevents.csv", events)
