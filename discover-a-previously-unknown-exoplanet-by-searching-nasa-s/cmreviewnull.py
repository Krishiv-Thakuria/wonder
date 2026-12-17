"""Correlated shifts for the published 216-entry holdout bank. No orbit refitting."""

from cmreviewbank import source, phase_clean, fetch, shifts, stats, bins, np, write
from hashlib import sha256


def run():
    a = phase_clean(fetch("test")[0])
    rows = source("cmdra_held.csv")
    assert len(rows) == 216 and len(a) == 9 and bins == 16384
    obs = max(float(r["score"]) for r in rows)
    secs = np.array([s for s, *_ in a])
    print(secs, obs, flush=True)
    assert list(secs) == [76, 77, 78, 79, 80, 82, 83, 84, 85]
    rng = np.random.default_rng(260199574208)
    n = 131072
    whole = np.broadcast_to(np.arange(bins), (9, bins))
    labels = ["separate", "three_blocks", "two_blocks", "common"]
    groups = [np.arange(9), np.arange(9) // 3, (secs >= 82).astype(int)]
    schedules = [rng.integers(0, bins, (g.max() + 1, n))[g] for g in groups] + [whole]
    peak = [np.full(d.shape[1], -np.inf) for d in schedules]
    check = []
    for i, r in enumerate(rows):
        p, e = float(r["p"]), float(r["e"])
        sign, way = int(r["sign"]), int(r["way"])
        b = np.stack([shifts(t, y, sig, p, e, way) for s, t, y, sig in a])
        real = stats(b[:, :, :1], sign)[0][0]
        assert abs(real - float(r["score"])) < 1e-6
        rec = dict(index=i, way=way, sign=sign, period=p, observed=real)
        for label, idx, z in zip(labels, schedules, peak):
            for start in range(0, len(z), 16384):
                end = start + 16384
                chunk = idx[:, start:end]
                v = np.stack([v[:, j] for v, j in zip(b, chunk)])
                np.maximum(z[start:end], stats(v, sign)[0], out=z[start:end])
            rec[label] = float(z.max())
        check.append(rec)
        if i % 24 == 0:
            print(i, flush=True)
    assert abs(peak[-1][0] - obs) < 1e-6
    out = []
    for label, z in zip(labels, peak):
        ge = int(sum(z >= obs - 1e-6))
        print(label, len(z), ge, z.max(), np.where(z >= obs - 1e-6)[0][:20])
        out.append(
            dict(
                mode=label,
                n=len(z),
                threshold=obs,
                reach=ge,
                median=np.median(z),
                q99=np.quantile(z, 0.99),
                q999=np.quantile(z, 0.999),
                maximum=max(z),
                sha256=sha256(z.astype("<f8").tobytes()).hexdigest(),
            )
        )
    write("cmreviewnull.csv", out)
    write("cmreviewchecks.csv", check)


if __name__ == "__main__":
    run()
