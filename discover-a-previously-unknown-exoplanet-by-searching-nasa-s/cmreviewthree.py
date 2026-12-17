"""Exact three-block tail via a hierarchy of necessary bounds on the original statistic."""

from cmreviewexact import (
    np,
    fetch,
    phase_clean,
    shifts,
    stats,
    bins,
    source,
    write,
    upper,
)


def tree(b, sign):
    # Each sector may be omitted in the leave-one part, or no sector for the pooled cut.
    groups = []
    order = []
    for i in range(3):
        u = b[i * 3 : i * 3 + 3]
        z = np.stack(
            [
                np.delete(u, k - i * 3, axis=0).sum(0)
                if i * 3 <= k < i * 3 + 3
                else u.sum(0)
                for k in range(10)
            ]
        )
        numer = (sign * z[:, :2]).reshape(20, -1)
        info = np.repeat(z[:, 2], 2, axis=0)
        positive = np.maximum(0, numer) ** 2 / np.where(info > 0, info, 1)
        j = np.argsort(positive[-2:].sum(0), kind="stable")
        order.append(j)
        groups.append(np.stack([positive, numer, info], axis=0)[:, :, j])
    levels = [np.stack(groups)]
    while levels[-1].shape[-1] > 1:
        a = levels[-1]
        z = np.maximum(a[:, :, :, ::2], a[:, :, :, 1::2])
        z[:, 2] = np.minimum(a[:, 2, :, ::2], a[:, 2, :, 1::2])
        levels.append(z)
    return levels[::-1], order


def solve(b, sign, tau):
    levels, order = tree(b, sign)
    cutoff = (np.r_[np.full(18, tau - 1.4), tau, tau] - 1e-5) ** 2
    out = {}
    nodes = 0
    queue = [(0, np.zeros((3, 1), dtype=int))]
    split = np.indices((2, 2, 2)).reshape(3, 8, 1)
    while queue:
        level, idx = queue.pop()
        u = levels[level]
        nodes += idx.shape[1]
        # Sum squared positive block significances bounds each pooled significance squared.
        # Also test the most favorable numerator and least possible information independently.
        v = sum(np.take(u[j], idx[j], axis=-1) for j in range(3))
        ok = (
            (v[0] >= cutoff[:, None])
            & (v[1] >= np.sqrt(np.maximum(0, v[2]) * cutoff[:, None]) - 1e-5)
        ).all(0)
        if not np.any(ok):
            continue
        a = idx[:, ok]
        if level < len(levels) - 1:
            child = (a[:, None, :] * 2 + split).reshape(3, -1)
            queue.extend(
                (level + 1, child[:, i : i + 4096])
                for i in range(0, child.shape[1], 4096)
            )
        else:
            selections = [order[i][a[i]] for i in range(3)]
            v = np.concatenate(
                [b[3 * i : 3 * i + 3, :, selections[i]] for i in range(3)]
            )
            scores = stats(v, sign)[0]
            for j in np.flatnonzero(scores >= tau):
                out[tuple(z[j] for z in selections)] = float(scores[j])
    return out, nodes


def verify():
    rng = np.random.default_rng(19013)
    for _ in range(4):
        b = rng.normal(size=(9, 3, 16))
        b[:, 2] = rng.choice([0, 5, 12], size=(9, 16))
        b[:, :2] *= np.sqrt(b[:, 2:3])
        idx = np.indices((16, 16, 16)).reshape(3, -1)
        v = np.concatenate([b[3 * i : 3 * i + 3, :, idx[i]] for i in range(3)])
        for sign in (1, -1):
            z = stats(v, sign)[0]
            for tau in [1.5, 2.3, 3.1]:
                d, _ = solve(b, sign, tau)
                assert set(d) == set(map(tuple, idx[:, z >= tau].T))


def run():
    verify()
    a = phase_clean(fetch("test")[0])
    assert [s for s, *_ in a] == [76, 77, 78, 79, 80, 82, 83, 84, 85]
    rows = source("cmdra_held.csv")
    limit = max(float(r["score"]) for r in rows) - 1e-6
    best = {}
    audit = []
    for k, r in enumerate(rows):
        p, e = float(r["p"]), float(r["e"])
        b = np.stack([shifts(t, y, sig, p, e, int(r["way"])) for _, t, y, sig in a])
        d, n = solve(b, int(r["sign"]), limit)
        # Check all triples on a reduced real grid that includes high scoring offsets.
        if d:
            ids = np.array(list(d), dtype=int)
            j = [
                np.unique(
                    np.r_[
                        np.linspace(0, bins - 1, 12).astype(int),
                        np.quantile(ids[:, i], np.linspace(0, 1, 20)).astype(int),
                    ]
                )
                for i in range(3)
            ]
            q = np.stack(np.meshgrid(*j, indexing="ij")).reshape(3, -1)
            v = np.concatenate([b[3 * i : 3 * i + 3, :, q[i]] for i in range(3)])
            z = stats(v, int(r["sign"]))[0]
            sets = list(map(set, j))
            assert set(map(tuple, q[:, z >= limit].T)) == {
                h for h in d if all(h[k] in sets[k] for k in range(3))
            }
        audit.append(
            dict(index=k, nodes=n, met=len(d), period=p, way=r["way"], sign=r["sign"])
        )
        for h, z in d.items():
            if h not in best or z > best[h][0]:
                best[h] = z, k
        if k % 12 == 0 or d:
            print(k, n, len(best), flush=True)
    assert len(rows) == 216 and (0, 0, 0) in best
    assert sum(i == j == k for i, j, k in best) == 61
    write("cmreviewthreeaudit.csv", audit)
    print(len(best), bins**3, len(best) / bins**3, max(best.values()), flush=True)
    from collections import Counter

    summary = Counter(k for z, k in best.values())
    maxima = {}
    for h, (z, k) in best.items():
        if k not in maxima or maxima[k][0] < z:
            maxima[k] = (z, *h)
    print(
        "Dimming winners", sum(q for k, q in summary.items() if rows[k]["sign"] == "1")
    )
    write(
        "cmreviewthree.csv",
        [
            dict(
                index=k,
                winning=summary[k],
                total=len(best),
                space=bins**3,
                sign=rows[k]["sign"],
                peak=maxima[k][0],
                first=maxima[k][1],
                middle=maxima[k][2],
                last=maxima[k][3],
            )
            for k in sorted(summary)
        ],
    )


if __name__ == "__main__":
    run()
