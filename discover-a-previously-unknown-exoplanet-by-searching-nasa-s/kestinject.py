"""Test confusion between the primary and a Gaia source using shifted real pixel data.
The out-of-transit noise is measured on the same target, source templates are synthetic.
"""

import sys

from kestloss import (
    Path,
    far,
    folded,
    leads,
    load,
    np,
    photos,
    positions,
    precision,
    read,
    response,
    tracks,
    windows,
    write,
)

trials = 10000
libsize = 96


def library(v):
    stars = [r for r in positions(v) if r["sep"] <= 14]
    if len(stars) < 2:
        return []
    k = v["kic"]
    clocks = tracks(v)
    r = clocks[0]
    out = []
    for f in photos(k):
        data = load(f)
        if data is None:
            continue
        q, ch, xy, uv, det, J, t, y, pos, ap = data
        fn, f0, offset, err = response(ch, xy, det, J, uv, y)
        templates = fn(far(stars, 2009 + (np.median(t) - 0.5) / 365.25))
        clean = ~np.array([folded(t, item) < 1.15 * item["d"] for item in clocks]).any(
            0
        )
        y = y / f0 * 1e6
        cov = precision(t, y, pos, clean)
        if cov is None:
            continue
        A = templates @ cov
        G = A @ templates.T
        for j, delta in enumerate(np.arange(1, libsize + 1) / (libsize + 1)):
            trial = dict(r, e=r["e"] + delta * r["p"])
            values = list(windows(t, y, pos, trial, clean, "point"))
            weight = sum(w[-1] for w in values)
            b = A @ sum(
                (loss * info for _, _, loss, info in values), np.zeros(y.shape[1])
            )
            for i in range(1, len(stars)):
                out.append(
                    dict(
                        kic=k,
                        q=q,
                        slot=j,
                        other=stars[i]["source"],
                        n=len(values),
                        a=b[0],
                        b=b[i],
                        aa=G[0, 0] * weight,
                        ab=G[0, i] * weight,
                        bb=G[i, i] * weight,
                    )
                )
        print(k, q, len(out), flush=True)
    return out


def draws(cases, observations):
    results = []
    for k, other in sorted({(r["kic"], r["other"]) for r in cases}):
        keep = [v for v in cases if v["kic"] == k and v["other"] == other]
        actual = [
            r
            for r in observations
            if r["kic"] == k
            and r["name"] == "trial"
            and r["kind"] == "point"
            and int(r["omit"]) == -1
        ]
        pri = actual[0]
        sec = next(x for x in actual if x["source"] == other)
        gap = float(pri["power"]) - float(sec["power"])
        amplitude = float(pri["num"]) / float(pri["den"])
        assert amplitude > 0
        # Equal expected matched-filter strength at the actual timings, not equal intrinsic eclipse depth.
        alt = amplitude * np.sqrt(float(pri["den"]) / float(sec["den"]))
        rng = np.random.default_rng(20171 + int(k))
        summed = np.zeros((trials, 6))
        for q in sorted({int(v["q"]) for v in keep}):
            z = [r for r in keep if int(r["q"]) == q]
            assert [int(v["slot"]) for v in z] == list(range(libsize))
            table = np.array(
                [[v[f] for f in ("n", "a", "b", "aa", "ab", "bb")] for v in z], float
            )
            summed += table[rng.integers(0, len(z), trials)]
        n, a, b, aa, ab, bb = summed.T
        for tag, x, y in [
            ("primary", amplitude, 0),
            ("other", 0, alt),
            ("noise", 0, 0),
        ]:
            left = np.maximum(0, a + x * aa + y * ab) ** 2 / np.maximum(aa, 1.0e-20)
            right = np.maximum(0, b + x * ab + y * bb) ** 2 / np.maximum(bb, 1.0e-20)
            diff = left - right
            results.append(
                dict(
                    kic=k,
                    other=other,
                    scenario=tag,
                    trials=trials,
                    primary_depth=x,
                    other_depth=y,
                    n_med=np.median(n),
                    observed_advantage=gap,
                    primary_wins=sum(diff > 0),
                    other_wins=sum(diff < 0),
                    at_least_observed=sum(diff >= gap),
                    median=np.median(diff),
                    lo=np.percentile(diff, 2.5),
                    hi=np.percentile(diff, 97.5),
                )
            )
            print(
                k,
                other,
                tag,
                sum(diff > 0),
                sum(diff < 0),
                sum(diff >= gap),
                round(gap, 2),
            )
    return results


if __name__ == "__main__":
    if "--measure" in sys.argv:
        f = Path("locate")
        f.mkdir(exist_ok=True)
        for v in leads:
            k = v["kic"]
            if not (len(sys.argv) == 2 or k in sys.argv[2:]):
                continue
            z = library(v)
            if z:
                file = f / (k + "lib.csv")
                write(file, z)
                draws(read(file), read(f / (k + "sources.csv")))
    else:
        write("kestconfusion.csv", draws(read("kestlib.csv"), read("kestsources.csv")))
