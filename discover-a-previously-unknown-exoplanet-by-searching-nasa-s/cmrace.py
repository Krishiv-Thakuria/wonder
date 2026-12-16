"""Fit only the original eight search visits. Compare extrapolation with two clocks."""

import cmjoint as j
from cmshape import (
    np,
    residual,
    least_squares,
    loss,
    objective,
    fit,
    write,
    p,
    e,
    sys,
)

sets = {
    "learn": [16, 24, 25, 26, 52, 57, 58, 59],
    "test": [76, 78, 79, 82, 83, 84, 85],
    "reserve": [56],
    "extra": [86],
}
dates = sorted(sum(sets.values(), []))


def baseline(a):
    return residual(
        a[:, 1], a[:, 2], a[:, 3], np.unique(a[:, -1], return_inverse=True)[1]
    )


def trends(a):
    bins = np.unique(a[:, -1], return_inverse=True)[1]

    def obj(dimming):
        return residual(a[:, 1], a[:, 2] + dimming, a[:, 3], bins)

    return obj


def proxy(a, q):
    # Each center has an independent time at cycle zero. Slopes in minutes per orbit.
    t = a[:, 0]
    n = np.rint((t - e) / p)
    dt = ((t - e) - p * n) * 1440
    x = np.zeros(len(t))
    for c, v, w, d in q.reshape(2, 4):
        offset = abs(dt - c - n * v)
        # Symmetric trapezoid with a rounded stellar center, binned at two minutes.
        duration = 0.5 * w
        z = np.mean(
            [
                np.clip(
                    (duration - abs(dt - c - n * v + tshift)) / (0.12 * duration), 0, 1
                )
                for tshift in [-0.8, -0.4, 0, 0.4, 0.8]
            ],
            axis=0,
        )
        x += (
            d * z * (0.6 + 0.4 * np.sqrt(np.maximum(0.0, 1 - (offset / duration) ** 2)))
        )
    return x


def seeds(a, wide=False):
    # Rank separate box trains by standardized residual sums to seed the fits.
    speed = np.arange(-39, 39.1, 1.0) if wide else np.arange(-8, 8.01, 0.25)
    out = []
    n = np.rint((a[:, 0] - e) / p)
    dt = (a[:, 0] - e - n * p) * 1440
    y = np.clip(-baseline(a), -4, 4)
    sizes = [34.0, 56.0, 82.0, 124.0, 190.0, 270.0]
    for side in [-1, 1]:
        centers = np.arange(75.0, 980.5 if wide else 480.5, 5) * side
        scores = np.zeros((len(speed), len(centers), len(sizes)))
        for i, h in enumerate(speed):
            x = np.rint(dt - n * h).astype(int) + 2500
            assert min(x) >= 0 and max(x) < 5000
            ct = np.bincount(x, minlength=5000).cumsum()
            flux = np.bincount(x, weights=y, minlength=5000).cumsum()
            for m, w in enumerate(sizes):
                lo = (centers + 2499 - w * 0.5).astype(int)
                hi = (centers + 2499 + w * 0.5).astype(int)
                cnt = ct[hi] - ct[lo]
                scores[i, :, m] = np.where(
                    cnt >= 30, (flux[hi] - flux[lo]) / np.sqrt(np.maximum(cnt, 1)), 0.0
                )
        out.append((scores, centers))
    trials = {"tied": [], "free": []}
    for method in trials:
        pair = np.array([np.maximum(g.max((1, 2)), 0.0) ** 2 for g, c in out])
        order = np.argsort(-pair.sum(0))
        for i in range(7 + len(speed)):
            start = []
            for side, (g, c) in enumerate(out):
                if i >= 7:
                    v = i - 7 if method == "tied" else (i - 7 + side * 22) % len(speed)
                else:
                    v = order[i] if method == "tied" else np.argsort(-pair[side])[i]
                l, m = np.unravel_index(g[v].argmax(), g[v].shape)
                start.extend([c[l], speed[v], sizes[m], 1300.0])
            trials[method].append(np.array(start))
    return trials


def clocks(a, prior=None):
    obj = trends(a)
    best = {}
    base = baseline(a)
    for model, starts in seeds(a, prior is not None).items():
        trials = []
        ind = [0, 1, 2, 3, 4, 6, 7] if model == "tied" else list(range(8))
        bounds = np.array(
            [[-500, -9, 16, 0, 55, -9, 16, 0], [-55, 9, 300, 4000, 500, 9, 300, 4000]]
        )

        if prior is not None:
            bounds = np.array(
                [
                    [-1000, -40, 16, 0, 55, -40, 16, 0],
                    [-55, 40, 300, 4000, 1000, 40, 300, 4000],
                ]
            )
            starts.append(prior[model])
        if model == "free" and prior is not None:
            starts.append(best["tied"])

        def fill(x):
            pars = np.zeros(8)
            pars[ind] = x
            if model == "tied":
                pars[5] = pars[1]
            return pars

        def f(x):
            return obj(proxy(a, fill(x)))

        for start in starts:
            v = least_squares(
                f,
                start[ind],
                bounds=bounds[:, ind],
                x_scale=np.tile([60, 2, 60, 1000], 2)[ind],
                loss="soft_l1",
                f_scale=1.8,
                max_nfev=65,
            )
            gain = (loss(base) - loss(v.fun)).sum()
            trials.append((gain, fill(v.x)))
        best[model] = max(trials, key=lambda x: x[0])[1]
    return best


def orbit(a, way):
    trials = []
    for shift in [-1.5, 0.0, 1.5]:
        x = np.array([0, shift, 0, 0, 0, 0, 1.45])
        q, gain, n = fit(a, way, x, keep=np.array([0, 1, 6]), nfev=60)
        trials.append((gain, q))
    return max(trials, key=lambda x: x[0])[1]


def run(key, w):
    full = j.data(key, w)
    assert sorted(set(full[:, 4])) == dates
    a = full[np.isin(full[:, 4], sets["learn"])]
    wide = "--wide" in sys.argv
    prior = None
    if wide:
        prior = {
            r["model"]: np.array([float(r["x" + str(i)]) for i in range(8)])
            for r in j.source(f"cmrace_{key}{w}.csv")
            if r["model"] in ["tied", "free"]
        }
    pars = clocks(a, prior)
    for label, way in [("forward", 1), ("reverse", -1)]:
        pars[label] = orbit(a, way)
    obj = trends(full)
    base = baseline(full)
    results = []
    details = []
    for model, x in pars.items():
        if model in ("tied", "free"):
            dim = proxy(full, x)
        else:
            way = 1 if model == "forward" else -1
            dim = objective(full, way, sub=7)[1](x)
        change = loss(base) - loss(obj(dim))
        groups = {}
        for name, s in sets.items():
            groups[name] = change[np.isin(full[:, 4], s)].sum()
            for sector in s:
                k = full[:, 4] == sector
                details.append(
                    dict(
                        key=key,
                        w=w,
                        model=model,
                        split=name,
                        sector=sector,
                        n=int(k.sum()),
                        gain=change[k].sum(),
                        peak=max(dim[k]),
                        minutes=2 * sum(dim[k] > 500.0),
                    )
                )
        print(
            key,
            w,
            model,
            np.round(x, 4),
            np.round(list(groups.values()), 2),
            flush=True,
        )
        results.append(
            dict(
                key=key,
                w=w,
                model=model,
                **groups,
                **{f"x{i}": val for i, val in enumerate(x)},
                **({"x7": ""} if len(x) == 7 else {}),
            )
        )
    label = "cmwide" if wide else "cmrace"
    write(f"{label}_{key}{w}.csv", results)
    write(f"{label}parts_{key}{w}.csv", details)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
