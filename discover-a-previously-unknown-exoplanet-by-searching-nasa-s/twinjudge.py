"""Test fixed transit predictions for 21 binaries. Rotate the planet clock per visit."""

from twinclean import systems, raw, prepare, source, np, pos, write
import sys

B = 16384
draws = 32768


def stellar_rows():
    return {
        r["tic"]: {k: float(v) if k != "tic" else v for k, v in r.items()}
        for r in source("twinstars.csv")
    }


def weights(z, sd, norm):
    s = sd.mean() / norm
    return np.column_stack(
        [-np.clip(z / sd, -4, 4) / s, np.full(len(z), 1 / s**2), np.ones(len(z))]
    )


def fold(t, y, sd, g, p, e, way, norm):
    """For each star and epoch bin, accumulate both fluxes, weights and counts."""
    w = weights(y, sd, norm)
    ap = g["ab"] * (p / g["pb"]) ** (2 / 3)
    r = (t - e) / p
    X = way * g["ab"] * pos(t, g) if way else np.zeros((1, len(t)))
    out = np.zeros((len(X), 4, B))
    for j, x in enumerate(X):
        l = (
            np.ceil((r - np.arcsin((x + g["chord"]) / ap) / (2 * np.pi)) * B).astype(
                int
            )
            % B
        )
        h = (
            np.ceil((r - np.arcsin((x - g["chord"]) / ap) / (2 * np.pi)) * B).astype(
                int
            )
            % B
        )
        for i, u in enumerate(w.T):
            v = np.bincount(l, u, minlength=B) - np.bincount(h, u, minlength=B)
            out[j, i] = v.cumsum() + u[l > h].sum()
    for bank in out:
        bank[:, bank[3] < 0.5] = 0.0
    return out


def direct(t, y, sd, g, p, e, way, norm):
    angle = (t - e) * 2 * np.pi / p
    x = g["ab"] * (p / g["pb"]) ** (2 / 3) * np.sin(angle)
    a = way * g["ab"] * pos(t, g) if way else np.zeros((1, len(t)))
    return (abs(x - a) < g["chord"]) & (np.cos(angle) > 0)


def S(x, sign):
    return sign * x[..., :2, :] / np.sqrt(np.maximum(1e-7, x[..., 2:3, :]))


def statistic(table, sign):
    sec = table.sum(1)
    star = table.sum(0)
    total = sec.sum(0)
    z = S(total, sign)
    omit = S(total - sec, sign).min((0, 1))
    weakest = S(star, sign).min((0, 1))
    score = np.minimum(z.min(0), omit + 1.8)
    ok = ((sec[:, 3] >= 8).sum(0) >= 2) & (total[3] >= 32)
    if len(star) == 2:
        ok &= star[:, 3].min(0) >= 10
        score = np.minimum(score, weakest + 1.8)
    return np.where(ok, score, -1e3), z, omit, weakest, sec


def compare(data, g, r, rolls):
    p, e = float(r["p"]), float(r["e"])
    k, way, sign = r["tic"], int(r["way"]), int(r["sign"])
    ident = dict(tic=k, way=way, sign=sign, rank=int(r["rank"]))
    norm = np.median([sd.mean() for _, _, _, sd in data])
    events = []
    series = []
    for j, (sector, t, y, sd) in enumerate(data):
        w = weights(y, sd, norm)
        masks = direct(t, y, sd, g, p, e, way, norm)
        vals = masks.astype(float) @ w
        cyc = np.rint((t - e) / p).astype(int)
        for a, mask in enumerate(masks):
            for c in np.unique(cyc[mask]):
                q = mask & (cyc == c)
                events.append(
                    dict(
                        **ident,
                        sector=sector,
                        star=a + 1 if way else 0,
                        cycle=c,
                        n=q.sum(),
                        first=t[q].min(),
                        last=t[q].max(),
                        pdc=-sign * y[q, 0].mean(),
                        sap=-sign * y[q, 1].mean(),
                    )
                )
        if rolls is None:
            series.append(vals[:, :, None])
        else:
            bank = fold(t, y, sd, g, p, e, way, norm)
            np.testing.assert_allclose(bank[:, :, 0], vals, atol=1e-6)
            series.append(bank[:, :, rolls[j]])
    score, z, omit, weakest, sec = statistic(np.stack(series), sign)
    n = sec[:, 3, 0] >= 8
    positive = (((sign * sec[:, :2, 0]).min(1) > 0) & n).sum()
    result = dict(
        **ident,
        p=p,
        e=e,
        coarse=float(r["z"]),
        score=score[0],
        pdc=z[0, 0],
        sap=z[1, 0],
        omit=omit[0],
        weakest=weakest[0],
        sectors=n.sum(),
        positive=positive,
        cycles=len(set(u["cycle"] for u in events)),
        samples=sum(u["n"] for u in events),
    )
    return result, events, score


def run(hold):
    forecasts = source("twinpred.csv")
    stars = stellar_rows()
    rng = np.random.default_rng(993467)
    assert len(forecasts) == 1008 and len(stars) == 21
    trial = np.full(draws, -1000.0)
    results = []
    events = []
    stats = []
    for row in systems():
        k = row["tic"]
        g = stars[k]
        data, info = prepare(row, g, raw(row, "test" if hold else "train"))
        stats.extend(info)
        subset = [r for r in forecasts if r["tic"] == k]
        assert len(subset) == 48 and len(data) > 0
        rolls = (
            np.column_stack(
                [np.zeros(len(data), int), rng.integers(0, B, size=(len(data), draws))]
            )
            if hold
            else None
        )
        for r in subset:
            result, ev, z = compare(data, g, r, rolls)
            if hold:
                trial = np.maximum(trial, z[1:])
                result["single"] = int((z[1:] >= z[0]).sum())
            results.append(result)
            events.extend(ev)
        print(
            k,
            len(data),
            *[
                round(max(v["score"] for v in results[-48:] if v["sign"] == s), 2)
                for s in (1, -1)
            ],
            flush=True,
        )
    if hold:
        write("twinmax.csv", [dict(i=i, z=v) for i, v in enumerate(trial)])
        write("twintestclean.csv", stats)
        train = {
            (r["tic"], int(r["way"]), int(r["sign"]), int(r["rank"])): r
            for r in source("twinscores.csv")
        }
        for v in results:
            n = int((trial >= v["score"]).sum())
            prob = (1 + n) / (1 + draws)
            f = train[(v["tic"], v["way"], v["sign"], v["rank"])]
            passed = (
                prob <= 0.05
                and v["score"] >= 4.5
                and v["cycles"] >= 2
                and v["positive"] >= 0.65 * v["sectors"]
                and float(f["score"]) >= 3
                and int(f["cycles"]) >= 2
            )
            v.update(training=f["score"], ge=n, tail=prob, passed=int(passed))
        print(
            "passes",
            sum(r["passed"] for r in results),
            "95% max",
            np.quantile(trial, 0.95),
        )
    name = "twinheld" if hold else "twinscores"
    write(name + ".csv", results)
    write(name + "_events.csv", events)


if __name__ == "__main__":
    run("--held" in sys.argv)
