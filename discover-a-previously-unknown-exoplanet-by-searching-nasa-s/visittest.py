"""Check sparse period folding, injected dimming recovery and a brightening control."""

from visitscan import sweep, search, rate, np, write


def exact():
    rng = np.random.default_rng(122)
    f = []
    for j in range(20):
        t = 1500 * rate + j * 1087
        y = rng.normal(size=(620, 2)).astype("f4")
        y[:, 1] = y[:, 0] + 0.17 * y[:, 1]
        y[rng.random(len(y)) < 0.15] = -100
        f.append((t, y, None, str(j)))
    for d in [0.025, 0.05, 0.1]:
        ref, x = sweep(f, d, 0.51, 0.53)
        assert len(x) > 0
        for p, ep, sign, score, n, nv in x[:: max(1, len(x) // 40)]:
            phases = range(0, int(np.ceil(p)), round(d * rate / 4))
            z = np.zeros((len(phases), 2))
            counts = np.zeros(len(phases), int)
            files = np.zeros(len(phases), int)
            for start, y, _, _ in f:
                cycles = np.arange(-1, 100)
                ix = (
                    np.floor(cycles * p + 0.5).astype(int)[None, :]
                    + np.array(phases)[:, None]
                    + (ref - start)
                )
                a, b = np.where((ix >= 0) & (ix < len(y)))
                values = y[ix[a, b]]
                good = values[:, 0] > -50
                np.add.at(z, a[good], values[good])
                np.add.at(counts, a[good], 1)
                files[np.unique(a[good])] += 1
            scores = np.min(z * sign, axis=1) / np.sqrt(np.maximum(1, counts))
            scores[(counts < 6) | (files < 4)] = -np.inf
            best = np.argmax(scores)
            assert (
                phases[best] == ep
                and n == counts[best]
                and nv == files[best]
                and np.isclose(score, scores[best])
            )
        print("matched independent folding", d, len(x))


def inject():
    rng = np.random.default_rng(51525)
    source = {}
    p = 1.4397
    e = 2200.227
    for i, u in enumerate(np.linspace(2200, 2285, 24) + rng.uniform(0, 2, 24)):
        t = np.arange(u, u + 1.65, 1 / 1440)
        phase = (t - u) / 0.06851
        obs = phase % 1 < 0.70
        t = t[obs]
        r = phase[obs] * 2 * np.pi
        y = (
            1
            + (120 * np.cos(r) + 85 * np.sin(2 * r) + rng.normal(0, 240, size=len(t)))
            * 1e-6
        )
        y[abs((t - e + p / 2) % p - p / 2) < 0.025] -= 0.00043
        y[abs((t - e - 0.59 + p / 2) % p - p / 2) < 0.025] += 0.00043
        source[str(i)] = np.column_stack(
            (t, y, np.full(len(t), 0.00024), y, np.zeros(len(t)), np.degrees(r) % 360)
        )
    clocks, events = search("synthetic", [dict(file_key=k) for k in source], [], source)
    for sign in (1, -1):
        r = next(v for v in clocks if v["rank"] == 1 and v["sign"] == sign)
        assert abs(r["period"] / p - 1) < 0.001
        assert (
            abs((r["epoch"] - e - (0.59 if sign < 0 else 0) + p / 2) % p - p / 2)
            < 0.025
        )
    write("visitmock.csv", clocks)
    write("visitmockevents.csv", events)


if __name__ == "__main__":
    exact()
    inject()
