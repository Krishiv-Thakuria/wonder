"""Check sky-plane pair linking on planted events and a previously examined binary."""

from doubletscore import (
    real,
    prepare,
    seeds,
    shortlist,
    measure,
    evaluate,
    np,
    tau,
    pos,
    write,
)
import sys


def compare(data, g, sign, p, e):
    winners, pairs, links = shortlist(data, g, sign)
    fixed = measure(data, g, np.array([[p, e]]))
    observed = evaluate(fixed, sign)[0][0]

    def match(a, b):
        lo = data[0][1][0]
        hi = data[-1][1][-1]
        delta = (b - e + 0.5 * p) % p - 0.5 * p
        # Compare to the correct passage at both ends of the observed time span.
        return (
            abs(a / p - 1) < 0.002
            and max(abs(delta + np.rint((t - b) / p) * (a - p)) for t in [lo, hi])
            < 0.055
        )

    rank = next((r["rank"] for r in winners if match(r["p"], r["e"])), 0)
    hit = next((r for r in winners if r["rank"] == rank), {})
    return dict(
        tic=g["tic"],
        p=p,
        e=e,
        visits=len(data),
        pairs=len(pairs),
        links=len(links),
        at_truth=observed,
        rank=rank,
        recovered=hit.get("p", ""),
        epoch=hit.get("e", ""),
        score=hit.get("score", ""),
        top=winners[0]["score"] if winners else "",
    )


def cm():
    import cmclean as b, cmfull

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
    data = prepare(obs, g)
    result = []
    for subset in [data, [v for v in data if v[0] >= 76]]:
        r = compare(subset, g, 1, 27.93320342473216, 2318.6929101769497)
        print(r, flush=True)
        result.append(r)
    write("doubletcm.csv", result)


def shape(t, p, e, g):
    radius = (p / g["pb"]) ** (2 / 3)
    offsets = (np.arange(7) + 0.5) / 7 - 0.5
    v = t[:, None] + offsets * np.percentile(np.diff(t), 15)
    x = pos(v, g)
    a = tau * (v - e) / p
    xp = radius * np.sin(a)
    sep = abs(x - xp) / np.array([g["da"], g["db"]])[:, None, None]
    intensity = 0.58 + 0.42 * np.sqrt((1 - sep**2).clip(0))
    return np.mean(intensity * (sep < 1) * (np.cos(a) > 0), axis=2)


def trial(g, obs):
    rng = np.random.default_rng([int(g["tic"]), 119951])
    # Place the first conjunction in a randomly selected training sector.
    # Accept based only on sampling times and the binary eclipse mask.
    for j in range(180):
        p = np.exp(rng.uniform(np.log(max(5, 4.1 * g["pb"])), np.log(45.0)))
        _, u, _ = obs[rng.integers(len(obs))]
        e = rng.uniform(u[0], u[-1])
        ok = 0
        for s, t, y in obs:
            ph = (t - g["ep"]) / g["pb"]
            allow = (
                abs((ph + 0.25) % 0.5 - 0.25)
                > g["mask"] + 0.6 * np.percentile(np.diff(t), 15) / g["pb"]
            )
            a = t[allow]
            v = tau * (a - e) / p
            use = np.cos(v) > 0
            dist = pos(a, g) - (p / g["pb"]) ** (2 / 3) * np.sin(v)
            hit = (abs(dist) < np.array([g["da"], g["db"]])[:, None]) & use
            counts = np.rint((a - e) / p)
            if any(
                np.min(hit[:, counts == k].sum(1)) >= 3
                for k in np.unique(counts[hit.any(0)])
            ):
                ok += 1
        if ok >= 2:
            return p, e, j + 1
    return None


def inject():
    rows = []
    for v, g, obs in real():
        q = trial(g, obs)
        if q is None:
            print(v["tic"], "insufficient", flush=True)
            continue
        p, e, n = q
        profiles = {s: shape(t, p, e, g).sum(0) for s, t, y in obs}
        for amp in [5000, 10000]:
            data = prepare(
                [(s, t, y - amp * profiles[s][:, None]) for s, t, y in obs], g
            )
            r = compare(data, g, 1, p, e)
            rows.append(dict(amp=amp, attempt=n, **r))
            print(
                v["tic"],
                amp,
                round(p, 3),
                r["rank"],
                round(r["at_truth"], 2),
                r["links"],
                flush=True,
            )
        write("doubletinject.csv", rows)


if __name__ == "__main__":
    if "--cm" in sys.argv:
        cm()
    else:
        inject()
