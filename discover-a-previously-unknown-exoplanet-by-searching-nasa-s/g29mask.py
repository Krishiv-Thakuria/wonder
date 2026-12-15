"""Predict G29-38's local curvature from more distant flux on either side of a gap."""

from astropy.timeseries import LombScargle
from scipy.ndimage import maximum_filter1d
from scipy.signal import find_peaks
from scipy.stats import median_abs_deviation as mad

from emberbridge import base, day, np, read, retrieve, write
from emberrun import selected


def test(t, y, r, reach):
    p, e, d = [float(r[k]) for k in ("period", "epoch", "duration")]
    sign = int(r["sign"])
    w = round(d * day)
    # Match the gap-aware 20 s event grid. Allow sparse missing samples.
    n = int(np.ceil((t[-1] - t[0]) * day)) + 1
    idx = np.rint((t - t[0]) * day).astype(int)
    filled = np.bincount(idx, minlength=n)
    vec = np.zeros(n)
    vec[idx] = y[:, 1]
    cycles = np.arange(
        int(np.floor((t[0] - e) / p)) - 2, int(np.ceil((t[-1] - e) / p)) + 3
    )
    centers = np.rint(
        (e + cycles * p - t[0]) * day + (0.5 if w % 2 == 0 else 0.0)
    ).astype(int)
    centers = centers[(centers >= 0) & (centers < n)]
    # Leave the entire center and both side averages out of the training set.
    off = round(w * 1.3)
    edge = off + int(np.ceil(w / 2))
    exclude = np.zeros(n, dtype=bool)
    exclude[centers] = True
    exclude = maximum_filter1d(exclude, 2 * edge + 1)
    reach = max(reach, edge + 25)
    cdf = np.r_[0, np.cumsum(filled == 1)]
    a = np.arange(n)
    usable = (a >= reach) & (a < n - reach) & (filled == 1)

    def coverage(offset, length):
        j = a + offset - length // 2
        return cdf[np.clip(j + length, 0, n)] - cdf[np.clip(j, 0, n)]

    usable &= coverage(0, 2 * reach + 1) > 0.9 * (2 * reach + 1)
    for offset in [-off, 0, off]:
        usable &= coverage(offset, w) >= 0.71 * w
    train = usable & (~maximum_filter1d(exclude, 2 * reach + 1))
    # Additional spacing avoids giving too much weight to neighboring samples.
    ids = np.flatnonzero(train)[::4]
    keep = centers[usable[centers]]
    assert len(ids) > 350 and len(keep) >= 3
    avg = np.median(vec[train])
    assert avg > 0
    v = (vec / avg - 1) * 1.0e6
    v[filled != 1] = 0.0

    def target(x):
        def avg_at(offset):
            j = x[:, None] + np.arange(w) - w // 2 + offset
            return v[j].sum(1) / (filled[j] == 1).sum(1)

        return ((avg_at(-off) + avg_at(off)) * 0.5 - avg_at(0)) * sign

    lag = np.arange(edge + 2, reach + 1, 4)
    lag = np.r_[-lag, lag]
    scale = mad(v[train], scale="normal")

    def X(at):
        index = at[:, None] + lag
        assert not np.any(exclude[index])
        return np.column_stack([np.ones(len(at)), v[index] / scale])

    A = X(ids)
    z = target(ids)
    pen = np.eye(A.shape[1]) * 0.02 * len(ids)
    pen[0, 0] = 0.0
    co = np.linalg.solve(A.T @ A + pen, A.T @ z)
    prediction = X(keep) @ co
    obs = target(keep)
    resid = obs - prediction
    # Hidden clock chosen using the data. Errors are descriptive scatter only.
    row = dict(
        rank=r["rank"],
        sign=sign,
        p=p,
        d=d,
        reach=reach,
        edge=edge,
        training=len(ids),
        n=len(keep),
        observed=obs.mean(),
        predicted=prediction.mean(),
        remaining=resid.mean(),
        se=resid.std(ddof=1) / np.sqrt(len(keep)),
        corr=np.corrcoef(obs, prediction)[0, 1],
    )
    events = [
        dict(
            rank=r["rank"],
            sign=sign,
            reach=reach,
            center=t[0] + ix / day,
            observed=x,
            predicted=y0,
            remaining=x - y0,
        )
        for ix, x, y0 in zip(keep, obs, prediction)
    ]
    return row, events


if __name__ == "__main__":
    rows = read(base / "g29_input.csv")
    t, y, _, sha = retrieve(rows[0]["file"])
    assert all(r["sha"] == sha for r in rows)
    stats = []
    events = []
    for r in rows:
        if selected(r):
            for k in [105, 165]:
                x, z = test(t, y, r, k)
                stats.append(x)
                events += z
                print(
                    x["sign"],
                    x["rank"],
                    k,
                    x["n"],
                    *[
                        round(x[q], 2)
                        for q in ["observed", "predicted", "remaining", "se", "corr"]
                    ],
                    flush=True,
                )
    write("g29test.csv", stats)
    write("g29events.csv", events)
    r = rows[0]
    p, e, d = [float(r[k]) for k in ("period", "epoch", "duration")]
    ok = abs((t - e + p / 2) % p - p / 2) > 2 * d
    f, a = LombScargle(t[ok], y[ok, 1]).autopower(
        minimum_frequency=10, maximum_frequency=500, samples_per_peak=7
    )
    ids = find_peaks(a, distance=8)[0]
    top = ids[np.argsort(-a[ids])[:20]]
    write(
        "g29power.csv",
        [dict(f=f[j], power=a[j], minutes=1440 / f[j], waves=p * f[j]) for j in top],
    )
