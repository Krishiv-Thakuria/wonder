"""Rank periods inferred from two independent transiting pairs in full-frame data."""

from doubletseed import seeds, real, prepare, np, tau, pos, write, Path
from ctypes import CDLL, c_int, c_double
from numpy.ctypeslib import ndpointer


def inputs(data, g):
    out = []
    for s, t, y, sd in data:
        x = pos(t, g)
        weight = 1000.0 / sd.mean()
        w = -np.clip(y / sd, -4.0, 4.0) * weight
        out.append(np.column_stack([t, x.T, w, np.full(len(t), weight**2)]))
    return out


def measure(data, g, proposals):
    samples = inputs(data, g)
    edges = np.r_[0, np.cumsum([len(x) for x in samples])].astype("i4")
    a = np.ascontiguousarray(np.vstack(samples), dtype="d")
    orbits = np.ascontiguousarray(proposals[:, :2], dtype="d")
    o = np.zeros((len(orbits), len(data), 2, 4))
    lib = CDLL(str(Path("doublet.so").resolve()))
    ref = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    lib.collect.argtypes = [
        c_int,
        ref,
        c_int,
        ndpointer(dtype=np.int32),
        c_double,
        c_double,
        c_double,
        c_int,
        ref,
        ref,
    ]
    lib.collect.restype = c_int
    assert (
        lib.collect(
            len(a),
            a,
            len(data),
            edges,
            g["pb"],
            g["da"],
            g["db"],
            len(orbits),
            orbits,
            o,
        )
        == 0
    )
    return o


def direct(segment, g, p, e):
    # Independent inverse projection using both edges of each stellar chord.
    t = segment[:, 0]
    r = (p / g["pb"]) ** (2 / 3)
    angle = tau * ((t - e + 0.5 * p) % p - 0.5 * p) / p
    terms = np.c_[segment[:, 3:], np.ones(len(t))]
    result = []
    for j, dr in enumerate([g["da"], g["db"]]):
        x = segment[:, 1 + j]
        ok = (angle > np.arcsin((x - dr) / r)) & (angle < np.arcsin((x + dr) / r))
        result.append(terms[ok].sum(0))
    return np.array(result)


def evaluate(x, sign, training=True):
    # x has dimensions clock, sector, star, (corrected, aperture, weight, count)
    def score(m):
        return (sign * m[..., :2]).min(axis=-1) / np.sqrt(m[..., 2].clip(1e-18))

    stars = x.sum(1)
    sectors = x.sum(2)
    full = stars.sum(1)
    together = score(full)
    weak = score(stars).min(1)
    keep = (stars[:, :, 3].min(1) >= 3) & (full[:, 3] >= 12)
    val = np.minimum(together, weak + 1.6)
    if training:
        active = sectors[:, :, 3] >= 5
        keep &= active.sum(1) >= 2
        drop = score(full[:, None, :] - sectors).min(1)
        val = np.minimum(val, drop + 1.8)
    return np.where(keep, val, -1000.0), together, weak


def shortlist(data, g, sign):
    rows, links = seeds(data, g, sign)
    if not len(links):
        return [], rows, links
    x = measure(data, g, links)
    val, both, weak = evaluate(x, sign)
    sampled = inputs(data, g)
    out = []
    for k in np.argsort(-val, kind="stable"):
        if val[k] < -100:
            break
        p, e, i, j = links[k]
        if any(abs(p / v["p"] - 1) < 0.001 for v in out):
            continue
        # Explicitly reproduce every winning score by mapping each observation back into phase.
        for col, segment in enumerate(sampled):
            np.testing.assert_allclose(
                direct(segment, g, p, e), x[k, col], rtol=1e-8, atol=1e-8
            )
        totals = x[k].sum(0)
        result = dict(
            tic=g["tic"],
            sign=sign,
            rank=len(out) + 1,
            p=p,
            e=e,
            score=val[k],
            both=both[k],
            weak=weak[k],
            samples=int(totals[:, 3].sum()),
            nA=int(totals[0, 3]),
            nB=int(totals[1, 3]),
            links=len(links),
        )
        for label, r in [("a", rows[int(i)]), ("b", rows[int(j)])]:
            for f in ("sector", "ta", "tb", "velocity", "speed_period", "za", "zb"):
                result[label + "_" + f] = r[f]
        out.append(result)
        if len(out) >= 6:
            break
    return out, rows, links


def run():
    table = []
    counts = []
    for v, g, obs in real():
        a = prepare(obs, g)
        for sign in [1, -1]:
            winners, rows, z = shortlist(a, g, sign)
            table.extend(winners)
            print(
                v["tic"],
                sign,
                len(rows),
                len(z),
                len(winners),
                np.round([winners[0]["p"], winners[0]["score"]], 3) if winners else "-",
                flush=True,
            )
            counts.append(
                dict(
                    tic=v["tic"],
                    sign=sign,
                    pairs=len(rows),
                    links=len(z),
                    n=len(winners),
                    high=sum(t["score"] >= 4.5 for t in winners),
                )
            )
    write("doubletpred.csv", table)
    write("doubletcounts.csv", counts)


if __name__ == "__main__":
    run()
