"""Use measured high-resolution separation to compare two unresolved hosts of a dip.
Fit the same binary to each quarter's median image, then project flux-loss images.
"""

import sys

from scipy.optimize import least_squares

from kestinject import libsize
from kestloss import (
    folded,
    leads,
    load,
    np,
    photos,
    precision,
    read,
    response,
    tracks,
    windows,
    write,
)


def models(fn, y, f0, sep, count):
    med = np.median(y, axis=0) / f0

    def model(x):
        m = fn([x[:2], x[:2] + sep])
        return m, (1 - count) * m[0] + count * m[1]

    def error(x):
        _, blend = model(x)
        return med - x[2] * blend - x[3]

    fit = least_squares(
        error, [0, 0, 1, 0], bounds=([-1, -1, 0.75, -0.05], [1, 1, 1.25, 0.05])
    )
    assert fit.success
    residual = -fit.fun / fit.x[2]
    pair, _ = model(fit.x)
    # Add the empirical deviation of the reconstructed image to each template equally.
    # This enforces the observed blend under a shared shape error at both nearby positions.
    return pair, pair + residual, fit.x, np.linalg.norm(residual) / np.linalg.norm(med)


def measure():
    v = leads[0]
    assert v["kic"] == "8280511"
    clocks = tracks(v)
    row = next(r for r in read("kestao.csv") if r["KOI"] == "1151")
    pa, sep = np.radians(float(row["PA"])), float(row["Sep"])
    offset = sep * np.array([np.sin(pa), np.cos(pa)])
    frac = 1 / (1 + 10 ** (0.4 * float(row["Dimag"])))
    summaries = []
    for f in photos(v["kic"]):
        q, ch, xy, uv, det, J, t, y, pos, ap = load(f)
        fn, f0, _, _ = response(ch, xy, det, J, uv, y)
        inside = np.array([folded(t, r) < 1.15 * r["d"] for r in clocks])
        clean = ~inside.any(0)
        yppm = y / f0 * 1e6
        inv = precision(t, yppm, pos, clean)
        pairs = {}
        for tag, ratio in [("i", frac), ("faint", 0.015), ("bright", 0.09)]:
            pair, adjusted, x, err = models(fn, y, f0, offset, ratio)
            pairs[tag + "-prf"] = pair
            pairs[tag + "-median"] = adjusted

        def project(r, slot, kind, good):
            vals = list(windows(t, yppm, pos, r, good, kind))
            weight = sum(w[-1] for w in vals)
            total = sum(
                (loss * info for _, _, loss, info in vals), np.zeros(y.shape[1])
            )
            for scenario, pair in pairs.items():
                if slot >= 0 and scenario != "i-median":
                    continue
                a, b = pair @ inv @ total
                gram = pair @ inv @ pair.T * weight
                summaries.append(
                    dict(
                        q=q,
                        scenario=scenario,
                        name=r["name"],
                        kind=kind,
                        slot=slot,
                        n=len(vals),
                        a=a,
                        b=b,
                        aa=gram[0, 0],
                        ab=gram[0, 1],
                        bb=gram[1, 1],
                    )
                )

        for i, r in enumerate(clocks):
            good = ~np.delete(inside, i, axis=0).any(0)
            for kind in ("point", "linear"):
                project(r, -1, kind, good)
        r = clocks[0]
        for j, delta in enumerate(np.arange(1, libsize + 1) / (libsize + 1)):
            project(dict(r, e=r["e"] + delta * r["p"]), j, "point", clean)
        print(q, len(summaries), flush=True)
    write("kestpair.csv", summaries)


def score(y):
    a, b, aa, ab, bb = y.T
    return np.maximum(a, 0) ** 2 / aa - np.maximum(b, 0) ** 2 / bb


def matrix(rows):
    return np.array([[r[t] for t in ("a", "b", "aa", "ab", "bb")] for r in rows], float)


def audit():
    table = read("kestpair.csv")
    measured = [r for r in table if r["slot"] == "-1"]
    rows = []
    for scenario, name, kind in sorted(
        {(r["scenario"], r["name"], r["kind"]) for r in measured}
    ):
        group = [
            r
            for r in measured
            if (r["scenario"], r["name"], r["kind"]) == (scenario, name, kind)
        ]
        assert sorted(int(r["q"]) for r in group) == list(range(18))
        y = matrix(group)
        z = y.sum(0)
        gap = score(z)
        loo = score(z - y)
        a, b, aa, ab, bb = z
        rows.append(
            dict(
                scenario=scenario,
                name=name,
                kind=kind,
                primary_depth=a / aa,
                secondary_depth=b / bb,
                cosine=ab / np.sqrt(aa * bb),
                power_gap=gap,
                omit_min=loo.min(),
                omit_max=loo.max(),
            )
        )
        if scenario == "i-median" and kind == "point" and name == "trial":
            observed = gap
            ampA = a / aa
            ampB = b / bb
    write("kestpairfit.csv", rows)
    # Independent noise phases by quarter with the observed timings masked out.
    draws = 50000
    rng = np.random.default_rng(115124)
    g = np.zeros((draws, 5))
    for q in range(18):
        t = [v for v in table if int(v["q"]) == q and int(v["slot"]) >= 0]
        assert [int(v["slot"]) for v in t] == list(range(libsize))
        g += matrix(t)[rng.integers(0, libsize, draws)]
    sims = []
    for tag, da, db in [("primary", ampA, 0), ("secondary", 0, ampB)]:
        y = g.copy()
        y[:, 0] += da * y[:, 2] + db * y[:, 3]
        y[:, 1] += da * y[:, 3] + db * y[:, 4]
        d = score(y)
        sims.append(
            dict(
                host=tag,
                n=draws,
                primary_wins=sum(d > 0),
                at_most_observed=sum(d <= observed),
                observed=observed,
                median=np.median(d),
                lo=np.percentile(d, 2.5),
                hi=np.percentile(d, 97.5),
            )
        )
        print(sims[-1])
    write("kestpairsim.csv", sims)


if __name__ == "__main__":
    if "--measure" in sys.argv:
        measure()
    audit()
