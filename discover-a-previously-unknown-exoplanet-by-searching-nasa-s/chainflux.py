"""Prepare paired measurements on the Kepler gap search. No transit schedule changes."""

from beatlist import read
from beatprofile import profiles, np, durations, extract


def masks(kic):
    result = []
    for v in read("chainmasks.csv"):
        if v["kic"] != kic:
            continue
        p, e, d = map(float, (v["p"], v["t"], v["dur"]))
        # Assign isolated windows a period much longer than the mission.
        if p < 0:
            p = 10000.0
        span = max(0.08175, d / 24 * 1.20)
        assert 0 < span < p * 0.4 and p > 0
        result.append((p, e, span))
    assert len(result) >= 3
    return result


def profile(kic, part):
    return profiles(kic, part, masks_only=masks(kic))[0]


def stats(prof, r):
    ix = durations.index(float(r["width"]))
    assert float(r["mode"]) == 0
    t, q, y = extract(prof, ix, r, 10.0, 0.0)
    n = len(t)
    both = y.sum(0) / np.sqrt(max(1, n))
    pos = y.min(1) > 0
    omit = (y.sum(0) - y.max(0)).min() / np.sqrt(n - 1) if n >= 2 else 0.0
    return dict(
        n=n,
        nq=len(np.unique(q)),
        positive=int(pos.sum()),
        positive_q=len(np.unique(q[pos])),
        pdc=both[0],
        sap=both[1],
        score=both.min(),
        omit=omit,
    ), [
        dict(
            kic=r["kic"],
            slot=r["slot"],
            band=r["band"],
            sign=r["sign"],
            q=b,
            t=a,
            pdc=z[0],
            sap=z[1],
        )
        for a, b, z in zip(t, q, y, strict=True)
    ]


if __name__ == "__main__":
    print("exclusions", sum(len(masks(v["kic"])) for v in read("chainstars.csv")))
