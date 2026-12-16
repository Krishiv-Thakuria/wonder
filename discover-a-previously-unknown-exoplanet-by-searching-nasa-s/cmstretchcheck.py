"""Calibrate width contrasts by inserting known shapes at the same binary phases."""

from cmstretch import j, np, predictions, test, grid, scores, write
from cmwindow import series, ep, pb
from pathlib import Path


def windows(a, s, pred):
    t, y, _ = series(s)
    y = y[:, 1]
    sig = a[a[:, 4] == s, 3][0]
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    for q in range(-24, 25):
        v = t - q * pb
        ok = sep > 0.047 + 1 / 1440
        parts = []
        for k in [0, 1]:
            tc = pred[s, k][0]
            arr = a[a[:, 4] == s]
            orig = arr[abs(arr[:, 0] - tc) < 100 / 1440]
            lo, hi = orig[0, 0], orig[-1, 0]
            take = ok & (v >= lo - 0.99 / 1440) & (v <= hi + 0.99 / 1440)
            if q:
                if take.sum() < 0.93 * len(orig):
                    break
                u = v[take]
                z = y[take]
                parts.append(
                    np.c_[
                        u, u, z - np.median(z), np.full(len(u), sig), np.full(len(u), s)
                    ]
                )
            else:
                parts.append(orig[:, :5])
        if len(parts) == 2:
            yield q, parts


def insert(obs, props, w0, offset):
    v = obs.copy()
    tc, w, u, z = props
    dt = (v[:, 0] - tc) * 1440 - offset
    for sub in np.arange(-3, 4) * 2 / 7:
        v[:, 2] -= np.interp((dt + sub) * w / w0, u, z, left=0.0, right=0.0) / 7
    return v


def primary():
    a = j.data("sap", 0)
    pred = predictions(a)
    w = np.array([[pred[s, k][1] for k in [0, 1]] for s in test])
    mean = w.mean(0)
    median = np.median(w)
    options = np.r_[grid, w.ravel(), mean, median]
    rows = []
    store = {}
    rng = np.random.default_rng(37086)
    for i, s in enumerate(test):
        key = {(s, k): pred[s, k] for k in [0, 1]}
        orig = 0
        for q, parts in windows(a, s, pred):
            orig += 1
            for noise in [0.0, 8.0] if q else [0.0]:
                offsets = np.clip(noise * rng.normal(size=2), -24, 24)
                for label, widths in (
                    [("single", [median] * 2), ("two", mean), ("orbit", w[i])]
                    if q
                    else [("data", w[i])]
                ):
                    injected = (
                        parts
                        if not q
                        else [
                            insert(obs, pred[s, k], widths[k], offsets[k])
                            for k, obs in enumerate(parts)
                        ]
                    )
                    r = scores(np.vstack(injected), key, options)
                    for method, l in [("fixed", -2), ("flex", -1)]:
                        for k in range(2):
                            v = r[k][l]
                            store[s, q, noise, label, method, k] = v
                            rows.append(
                                dict(
                                    sector=s,
                                    cycle=q,
                                    jitter=noise,
                                    kind=label,
                                    method=method,
                                    star=k + 1,
                                    n=len(parts[k]),
                                    offset=offsets[k],
                                    original=w[i, k],
                                    best=grid[np.argmax(v[: len(grid)])],
                                    actual=v[len(grid) + i * 2 + k],
                                    flipped=v[len(grid) + i * 2 + 1 - k],
                                    separate=v[-3 + k],
                                    common=v[-1],
                                )
                            )
        print(s, orig - 1, flush=True)
    write("cmstretchcal.csv", rows)
    return store


def metrics(mat):
    # Shape (draw, sector, star, choice). Compare alternatives on identical points.
    def tot(z):
        return z.sum((1, 2))

    same = tot(mat[:, :, :, -1])
    separate = mat[:, :, 0, -3].sum(1) + mat[:, :, 1, -2].sum(1)
    scores = mat[:, :, :, : len(grid)]
    split = scores.sum(1).max(2).sum(1)
    actual = sum(
        mat[:, i, k, len(grid) + 2 * i + k] for i in range(len(test)) for k in [0, 1]
    )
    flip = sum(
        mat[:, i, k, len(grid) + 2 * i + 1 - k]
        for i in range(len(test))
        for k in [0, 1]
    )
    fitted = scores.sum((1, 2)).max(1)
    return {
        "median": actual - same,
        "means": actual - separate,
        "fitted": actual - fitted,
        "splitfit": actual - split,
        "flip": actual - flip,
    }


def compare(store):
    rng = np.random.default_rng(5101)
    draws = 16384
    choices = {}
    dates = []
    for s in test:
        q = sorted({x[1] for x in store if x[0] == s and x[1]})
        dates.append(len(q))
        choices[s] = rng.integers(len(q), size=draws)
    out = []
    for method in ["fixed", "flex"]:

        def result(label, noise):
            data = []
            for s in test:
                q = sorted({x[1] for x in store if x[0] == s and x[3] == label})
                x = np.array(
                    [
                        [store[s, jj, noise, label, method, k] for k in [0, 1]]
                        for jj in q
                    ]
                )
                data.append(x if label == "data" else x[choices[s]])
            a = np.stack(data, axis=1)
            return {
                k: np.concatenate([v for v in chunks])
                for k, chunks in regroup(
                    [metrics(x) for x in np.array_split(a, 1 if len(a) == 1 else 16)]
                ).items()
            }

        real = result("data", 0.0)
        for noise in [0.0, 8.0]:
            for kind in ["single", "two", "orbit"]:
                v = result(kind, noise)
                for name, x in v.items():
                    ref = real[name][0]
                    low, mid, hi = np.percentile(x, [5, 50, 95])
                    out.append(
                        dict(
                            method=method,
                            kind=kind,
                            jitter=noise,
                            metric=name,
                            observed=ref,
                            trials=len(x),
                            n=sum(dates),
                            low=low,
                            median=mid,
                            high=hi,
                            reach=(x >= ref - 1.0e-7).sum(),
                            positive=(x > 0).sum(),
                        )
                    )
                    if name in ["splitfit", "means"]:
                        print(
                            method,
                            kind,
                            noise,
                            name,
                            round(ref, 2),
                            round(mid, 2),
                            round((x >= ref).mean(), 4),
                            flush=True,
                        )
    write("cmstretchsim.csv", out)


def regroup(rows):
    return {k: [v[k] for v in rows] for k in rows[0]}


if __name__ == "__main__":
    compare(primary())
