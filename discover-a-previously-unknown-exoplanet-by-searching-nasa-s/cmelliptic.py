"""Fit a mildly eccentric trajectory around CM Dra and estimate photon travel delays."""

from cmcrossing import (
    np,
    stars,
    j,
    dates,
    baseline,
    trends,
    profile,
    loss,
    start,
    propagate,
    source,
    p,
    pb,
    write,
    least_squares,
    param,
    statekeys,
)
from astropy.constants import c, R_sun
from pathlib import Path
import time, sys

day = (R_sun / c).to_value("day")
cases = [(16, 26, 86), (16,), (26,), (86,), (56,), ()]


def calibration(b, exclude):
    rows = [
        r
        for r in source("cmdisks.csv")
        if r["geometry"] == b.name and int(r["sector"]) not in exclude
    ]
    return np.array(
        [
            [
                np.median([float(r[f]) for r in rows if int(r["star"]) == k])
                for f in ("light", "u")
            ]
            for k in [1, 2]
        ]
    )


def evaluator(b, data, light, sub, delay=True, h=0.075):
    t = (data[:, 0, None] + ((np.arange(sub) + 0.5) / sub - 0.5) * 2 / 1440).ravel()
    S, C = np.sin(b.inc), np.cos(b.inc)
    speed_of_light = day * b.ab if delay else 0.0
    x, z = b.pair(t)
    origins = []
    for a in b.ratio * [-1, 1]:
        if delay:
            sx, sz = b.pair(t + speed_of_light * a * z * S)
        else:
            sx, sz = x, z
        origins.append((a * sx, a * sz * C))

    def compute(q, exact=False):
        vec = start(b, q, h)
        state = propagate(b, t, vec, h)
        X, Y, Z, U, V, W = state.T
        line = Z * S - Y * C
        dt = speed_of_light * line
        if exact:
            state = propagate(b, t + dt, vec, h)
            dt = speed_of_light * (state[:, 2] * S - state[:, 1] * C)
            X, Y, Z = propagate(b, t + dt, vec, h)[:, :3].T
        else:
            dt = dt / (1 - speed_of_light * (W * S - V * C))
            X, Y, Z = X + dt * U, Y + dt * V, Z + dt * W
        dist = np.stack(
            [
                np.hypot(X - u, Y * S + Z * C - v) * b.ab / r
                for (u, v), r in zip(origins, b.rad)
            ]
        ) + 100 * (line < 0)
        return profile(b, dist, q[-1], light).reshape(2, len(data), sub).mean(2)

    return compute


def objective(b, a, light):
    compute = evaluator(b, a, light, 3)
    ref = trends(a)
    base = loss(baseline(a)).sum()
    bounds = np.array(
        [
            [-140, -5, -0.07, -0.07, -1.6, -1.6, 0.45],
            [140, 5, 0.07, 0.07, 1.6, 1.6, 3.0],
        ]
    )
    scale = np.array([12, 0.45, 0.008, 0.008, 0.3, 0.3, 0.35])

    def fit(seed, model):
        use = np.array([0, 1, 4, 5, 6] if model == "low" else list(range(7)))

        def un(x):
            q = seed.copy()
            q[use] = x
            return q

        def f(x):
            q = un(x)
            residual = ref(compute(q).sum(0))
            # Regularize both shape coordinates with a 0.02 scale.
            prior = (q[2:4] / 0.02) ** 2
            return np.r_[
                residual, np.sign(q[2:4]) * np.sqrt(prior + prior**2 / (4 * 1.8**2))
            ]

        def jac(x):
            v = f(x)
            delta = scale[use] * 1.0e-4
            return np.array(
                [(f(x + d) - v) / m for d, m in zip(np.diag(delta), delta)]
            ).T

        res = least_squares(
            f,
            seed[use],
            jac=jac,
            bounds=bounds[:, use],
            x_scale=scale[use],
            loss="soft_l1",
            f_scale=1.8,
            max_nfev=55,
            ftol=1e-6,
        )
        q = un(res.x)
        return base - loss(res.fun).sum(), q, res.nfev

    return fit


def candidates(b, a, light):
    fit = objective(b, a, light)
    center = -np.cos(b.inc) * b.ab * (p / pb) ** (2 / 3) / b.rad[0]
    seeds = []
    for i, x in [
        (center, 0.0),
        (0.55 * center, -0.35),
        (center, 0.35),
        (0.55 * center - 0.35, 0.05),
    ]:
        for dp in (0.0, -1.4):
            seeds.append(np.array([0.0, dp, 0.0, 0.0, i, x, 1.45]))
    low = []
    for idx, seed in enumerate(seeds):
        val, q, it = fit(seed, "low")
        low.append((val, q, it))
        yield "low", idx, val, q, it
    low.sort(key=lambda x: -x[0])
    starts = [v[1].copy() for v in low[:3]]
    for k, h in [(-0.02, 0.0), (0.02, 0.0), (0.0, 0.012), (0.0, -0.012)]:
        q = low[0][1].copy()
        q[2:4] = [k, h]
        starts.append(q)
    for idx, seed in enumerate(starts):
        val, q, it = fit(seed, "shape")
        yield "shape", idx, val, q, it


def run():
    folder = Path("elliptic_cache")
    folder.mkdir(exist_ok=True)
    d = j.data("sap", 6)
    records = []
    for exclude in cases:
        label = "-".join(map(str, exclude)) or "none"
        for b in stars:
            f = folder / (label + "_" + b.name + ".csv")
            if not f.exists():
                tic = time.monotonic()
                a = d[~np.isin(d[:, 4], exclude)]
                light = calibration(b, exclude)
                out = []
                for model, i, val, q, it in candidates(b, a, light):
                    out.append(
                        dict(
                            omit=label,
                            geometry=b.name,
                            model=model,
                            seed=i,
                            penalized=val,
                            nfev=it,
                            **dict(zip(param, q)),
                            **dict(zip(statekeys, start(b, q))),
                        )
                    )
                    print(
                        label,
                        b.name,
                        model,
                        i,
                        round(val, 2),
                        it,
                        round(time.monotonic() - tic, 1),
                        flush=True,
                    )
                tmp = f.with_suffix(".tmp")
                write(str(tmp), out)
                tmp.replace(f)
            group = source(str(f))
            assert len(group) == 15
            records.extend(group)
    write("cmelliptic.csv", records)


def evaluate():
    d = j.data("sap", 6)
    best = source("cmelliptic.csv")
    rows = []
    for exclude in cases:
        label = "-".join(map(str, exclude)) or "none"
        for b in stars:
            light = calibration(b, exclude)
            fn = evaluator(b, d, light, 7)
            for model in ["low", "shape"]:
                r = max(
                    (
                        r
                        for r in best
                        if r["omit"] == label
                        and r["geometry"] == b.name
                        and r["model"] == model
                    ),
                    key=lambda v: float(v["penalized"]),
                )
                q = np.array([float(r[k]) for k in param])
                pred = fn(q, True)
                diff = abs(pred - fn(q)).max()
                assert diff < 0.1, diff
                changes = loss(baseline(d)) - loss(trends(d)(pred.sum(0)))
                for s in dates:
                    keep = d[:, 4] == s
                    rows.append(
                        dict(
                            omit=label,
                            geometry=b.name,
                            model=model,
                            seed=r["seed"],
                            sector=s,
                            held=int(s in exclude),
                            gain=changes[keep].sum(),
                            ppm=diff,
                            peak=pred[:, keep].max(),
                            earth=q[-1],
                            k=q[2],
                            h=q[3],
                        )
                    )
                print(
                    label,
                    b.name,
                    model,
                    np.round(
                        [sum(changes[d[:, 4] == s]) for s in exclude] or [sum(changes)],
                        1,
                    ),
                    flush=True,
                )
    write("cmellipticvisits.csv", rows)


if __name__ == "__main__":
    if "--evaluate" in sys.argv:
        evaluate()
    else:
        run()
