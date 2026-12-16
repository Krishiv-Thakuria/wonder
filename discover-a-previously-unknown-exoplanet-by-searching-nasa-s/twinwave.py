"""Try to predict the passing bright control with a shorter wave outside all events."""

from twinjudge import (
    systems,
    stellar_rows,
    source,
    np,
    raw,
    write,
    prepare,
    compare,
    direct,
)
from astropy.timeseries import LombScargle
from scipy.stats import median_abs_deviation as mad
from scipy.optimize import minimize_scalar
from twinclean import centered


def curve(t, p, h=1):
    return np.column_stack(
        [np.ones(len(t))]
        + [
            fun(2 * np.pi * t * m / p)
            for m in range(1, h + 1)
            for fun in (np.sin, np.cos)
        ]
    )


def fit(t, y, p, use, h):
    X = curve(t, p, h)
    w = use.astype(float)
    for _ in range(4):
        beta = np.linalg.lstsq(X * w[:, None], y * w[:, None], rcond=None)[0]
        residual = y - X @ beta
        sigma = mad(residual[use], scale="normal", axis=0)
        w = (
            use
            * np.minimum(
                1.0, 3.5 / np.maximum(0.1, np.max(abs(residual / sigma), axis=1))
            )
            ** 0.5
        )
    return (
        X[:, 1:] @ beta[1:],
        np.linalg.norm(beta[1:3], axis=0),
        np.std(residual[use, 1]) / np.std(y[use, 1]),
    )


def run():
    row = next(r for r in systems() if r["tic"] == "146712645")
    g = stellar_rows()[row["tic"]]
    r = next(r for r in source("twinheld.csv") if r["passed"] == "1")
    r["z"] = r["coarse"]
    p, e, way = float(r["p"]), float(r["e"]), int(r["way"])
    assert r["tic"] == row["tic"] and r["sign"] == "-1"
    stats = []
    dips = []
    scores = []
    bins = []
    for mode in ("train", "test"):
        obs = raw(row, mode)
        alternatives = {k: [] for k in ("observed", "sine", "two", "free")}
        for s, t, y in obs:
            u = centered((t - g["ep"]) / g["pb"])
            base = (np.abs(u) > g["mask"]) & (
                np.abs(centered(u - g["phase"])) > g["mask"]
            )
            mask = direct(t, None, None, g, p, e, way, None).any(0)
            # Exclude every sample near either predicted brightening on the raw grid.
            a = t[mask]
            use = base & (np.searchsorted(a, t + 0.15) == np.searchsorted(a, t - 0.15))
            f = np.arange(0.28, 15.0, 0.001)
            ls = LombScargle(t[use], y[use, 1])
            v = ls.power(f)
            f0 = f[np.argmax(v)]
            opt = minimize_scalar(
                lambda x: -ls.power(x),
                bounds=(f0 - 0.005, f0 + 0.005),
                method="bounded",
            )
            T = 1 / opt.x
            stats.append(
                dict(
                    sector=s,
                    mode=mode,
                    n=use.sum(),
                    period=T,
                    ratio=p / T,
                    power=-opt.fun,
                )
            )
            print(s, np.round([T, p / T, -opt.fun], 5))
            alternatives["observed"].append((s, t, y))
            for name, P, h in [("sine", p / 28, 1), ("two", p / 28, 2), ("free", T, 1)]:
                z, amp, scale = fit(t, y, P, use, h)
                alternatives[name].append((s, t, y - z))
                if name == "sine":
                    stats[-1].update(pdcamp=amp[0], sapamp=amp[1], noise_ratio=scale)
                    for cycle in np.unique(np.rint((a - e) / p)):
                        on = mask & (np.rint((t - e) / p) == cycle)
                        if not on.any():
                            continue
                        c = np.mean(t[on])
                        k = base & (abs(t - c) < 0.31)
                        j = np.floor((t - c) * 48 + 0.5).astype(int)
                        for b in np.unique(j[k]):
                            sel = k & (j == b)
                            bins.append(
                                dict(
                                    mode=mode,
                                    sector=s,
                                    cycle=cycle,
                                    t=np.mean(t[sel]),
                                    hour=(np.mean(t[sel]) - c) * 24,
                                    inwin=np.mean(on[sel]),
                                    fit=int(use[sel].all()),
                                    y=np.mean(y[sel, 1]),
                                    model=np.mean(z[sel, 1])
                                    + np.median((y - z)[use, 1]),
                                    n=sel.sum(),
                                )
                            )
        for tag, values in alternatives.items():
            a, _ = prepare(row, g, values)
            q, events, _ = compare(a, g, r, None)
            scores.append(dict(mode=mode, model=tag, **q))
            print(mode, tag, np.round([q["score"], q["sap"], q["pdc"]], 3))
            dips.extend(dict(mode=mode, model=tag, **v) for v in events)
    write("twinwave.csv", stats)
    write("twinwavescore.csv", scores)
    write("twinwaveevents.csv", dips)
    write("twinwaveplot.csv", bins)


if __name__ == "__main__":
    run()
