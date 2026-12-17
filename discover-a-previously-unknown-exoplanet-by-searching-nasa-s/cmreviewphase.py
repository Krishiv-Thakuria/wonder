"""Identify which observations drive the high common-phase scores."""

from cmreviewbank import np, fetch, phase_clean, shifts, stats, bins, source, write, windows


def mask(t, r, offset):
    p = float(r["p"])
    return np.logical_or.reduce(
        list(windows(t, p, float(r["e"]) + p * offset / bins, int(r["way"])))
    )


def run():
    a = phase_clean(fetch("test")[0])
    rows = source("cmdra_held.csv")
    winner = max(rows, key=lambda r: float(r["score"]))
    target = float(winner["score"])
    original = np.concatenate([mask(t, winner, 0) for _, t, _, _ in a])
    assert original.sum() == 283
    paths = []
    for r in rows:
        p, e = float(r["p"]), float(r["e"])
        b = np.stack([shifts(t, y, sig, p, e, int(r["way"])) for s, t, y, sig in a])
        paths.append(stats(b, int(r["sign"]))[0])
    best = np.max(paths, axis=0)
    winning = np.argmax(paths, axis=0)
    table = []
    for i in np.flatnonzero(best >= target - 1e-6):
        r = rows[winning[i]]
        k = (int(i) + bins // 2) % bins - bins // 2
        m = np.concatenate([mask(t, r, k) for _, t, _, _ in a])
        table.append(
            dict(
                bin=k,
                offset_minutes=k * float(r["p"]) * 1440 / bins,
                period=r["p"],
                way=r["way"],
                sign=r["sign"],
                rank=r["rank"],
                drift=r["drift"],
                score=best[i],
                n=m.sum(),
                same=(m & original).sum(),
                overlap=(m & original).sum() / m.sum(),
            )
        )
    write("cmreviewphase.csv", table)
    print(
        len(table),
        min(r["overlap"] for r in table),
        max(table, key=lambda r: r["score"]),
    )
    print(set((r["way"], r["rank"], r["period"]) for r in table))


if __name__ == "__main__":
    run()
