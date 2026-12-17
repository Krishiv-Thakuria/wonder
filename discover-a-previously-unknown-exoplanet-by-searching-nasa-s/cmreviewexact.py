"""Exact count for all 16,384 squared two-block phase shifts of the fixed CM Dra bank."""

from cmreviewbank import (
    fetch,
    phase_clean,
    shifts,
    stats,
    bins,
    source,
    write,
    np,
    windows,
)
from cmreviewphase import mask


def upper(a, sign):
    # With I >= 0 and U a signed dip sum, the positive part of pooled U/sqrt(I)
    # cannot exceed the Euclidean norm of the two positive standardized block sums.
    # Test both columns. A pass has to meet the threshold on each one.
    assert (a[2] >= 0).all() and (a[:2, a[2] == 0] == 0).all()
    return np.maximum(0, sign * a[:2]) ** 2 / np.where(a[2] > 0, a[2], 1)


def candidates(b, sign, limit):
    left = upper(b[:5].sum(0), sign)
    right = upper(b[5:].sum(0), sign)
    # Deliberately allow slack near the bound, then run the full statistic.
    d = (limit - 1.0e-5) ** 2
    i = np.flatnonzero(np.all(left + right.max(1)[:, None] >= d, axis=0))
    j = np.flatnonzero(np.all(right + left.max(1)[:, None] >= d, axis=0))
    if not len(i) or not len(j):
        return
    parts = []
    for l in i:
        jj = j[np.all(right[:, j] + left[:, l, None] >= d, axis=0)]
        if len(jj):
            parts.append(np.column_stack([np.full(len(jj), l), jj]))
            if len(parts) == 32:
                yield np.vstack(parts)
                parts = []
    if parts:
        yield np.vstack(parts)


def search(b, sign, limit):
    n = 0
    best = {}
    for pairs in candidates(b, sign, limit):
        n += len(pairs)
        for start in range(0, len(pairs), 4096):
            idx = pairs[start : start + 4096]
            v = np.concatenate([b[:5, :, idx[:, 0]], b[5:, :, idx[:, 1]]], axis=0)
            z = stats(v, sign)[0]
            for k in np.flatnonzero(z >= limit):
                best[tuple(idx[k])] = float(z[k])
    return n, best


def check():
    # Compare pruning to a full enumeration on small banks.
    rng = np.random.default_rng(10478)
    for _ in range(6):
        b = rng.normal(size=(9, 3, 48))
        b[:, 2] = rng.choice([0, 3, 15], size=(9, 48))
        b[:, :2] *= np.sqrt(b[:, 2:3])
        i, j = np.indices((48, 48)).reshape(2, -1)
        v = np.concatenate([b[:5, :, i], b[5:, :, j]], axis=0)
        for sign in (-1, 1):
            z = stats(v, sign)[0]
            for limit in (0.2, 1, 2):
                _, d = search(b, sign, limit)
                assert set(d) == set(zip(i[z >= limit], j[z >= limit]))


def run():
    check()
    a = phase_clean(fetch("test")[0])
    assert [s for s, *_ in a] == [76, 77, 78, 79, 80, 82, 83, 84, 85]
    rows = source("cmdra_held.csv")
    winner = max(rows, key=lambda r: float(r["score"]))
    original = np.concatenate([mask(t, winner, 0) for _, t, _, _ in a])
    limit = float(winner["score"]) - 1.0e-6
    best = {}
    audit = []
    for k, r in enumerate(rows):
        p, e = float(r["p"]), float(r["e"])
        b = np.stack([shifts(t, y, sig, p, e, int(r["way"])) for _, t, y, sig in a])
        n, d = search(b, int(r["sign"]), limit)
        audit.append(
            dict(index=k, tried=n, met=len(d), period=p, way=r["way"], sign=r["sign"])
        )
        for h, z in d.items():
            if h not in best or z > best[h][0]:
                best[h] = z, k
        if k % 36 == 0:
            print(k, n, len(best), flush=True)
    assert len(rows) == 216 and (0, 0) in best
    assert sum(i == j for i, j in best) == 61
    write("cmreviewexactaudit.csv", audit)
    out = []
    for (i, j), (z, k) in sorted(best.items()):
        r = rows[k]
        q1, q2 = [(int(q) + bins // 2) % bins - bins // 2 for q in (i, j)]
        m = np.concatenate([mask(t, r, q1 if s < 82 else q2) for s, t, _, _ in a])
        out.append(
            dict(
                left=q1,
                right=q2,
                index=k,
                period=r["p"],
                score=z,
                selected=m.sum(),
                original=(m & original).sum(),
                fraction=(m & original).sum() / m.sum(),
            )
        )
    write("cmreviewexact.csv", out)
    print(
        len(best),
        bins**2,
        len(best) / bins**2,
        sum(r["tried"] for r in audit),
        min(v["fraction"] for v in out),
        max(v["score"] for v in out),
    )


if __name__ == "__main__":
    run()
