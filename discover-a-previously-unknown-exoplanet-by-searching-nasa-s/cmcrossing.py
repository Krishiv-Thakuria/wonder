"""Integrate the outer trajectory with alternate stellar geometries."""

from cmstars import stars, np, pb
from cmdynamics import t0, fn, mu, p
from cmshape import (
    occult,
    re,
    source,
    loss,
    write,
    least_squares,
    statekeys,
    param,
)
from cmrace import j, trends, baseline, sets, dates
from functools import lru_cache


@lru_cache(maxsize=8)
def stellar_table(b, h):
    lim = int(2200 / h) + 10
    return lim, np.column_stack(b.pair(t0 + np.arange(-2 * lim, 2 * lim + 1) * h * 0.5))


def propagate(b, t, vec, h=0.075):
    lim, tab = stellar_table(b, h)
    v = np.ascontiguousarray(t - t0, dtype="d")
    out = np.empty((v.size, 6))
    assert (
        fn(
            h,
            lim,
            mu,
            b.ratio[0],
            tab,
            np.ascontiguousarray(vec, dtype="d"),
            v.size,
            v,
            out,
        )
        == 0
    )
    assert np.isfinite(out).all()
    return out


def start(b, q, h=0.075):
    dt, dp, k, f, iz, ix = q[:6]
    scale = b.rad[0] / (b.ab * (p / pb) ** (2 / 3))
    i = iz * scale
    j = ix * scale
    T = 28 * (p + dp / 1440.0)
    a = (T / (28 * pb)) ** (2 / 3)
    for z in range(6):
        s = 1 - k * k - f * f
        r = a * s / (1 + k)
        v = np.sqrt(mu / a / s)
        vt = v * (1 + k) * np.sqrt(1 + 0.75 * b.ratio.prod() / a**2)
        vr = v * f
        phase = -dt / 1440.0 * vt / r
        c, y = np.cos(phase), np.sin(phase)
        R = np.array([y, np.sin(i) * c, np.cos(i) * c])
        U = np.array([c, -np.sin(i) * y, -np.cos(i) * y])
        V = np.array([0, np.cos(i), -np.sin(i)])
        vec = np.r_[r * R, vr * R + vt * (U * np.cos(j) + V * np.sin(j))]
        if z == 5:
            return vec
        end = propagate(b, np.array([t0 + T]), vec, h)[0]
        angle = np.arctan2(
            end[0] * vec[2] - end[2] * vec[0], end[2] * vec[2] + end[0] * vec[0]
        )
        a *= 1 + angle / (3 * np.pi * 28)


def distances(b, t, vec, h=0.075):
    v = propagate(b, t, vec, h)[:, :3].T
    xp = v[0] * b.ab
    c = np.cos(b.inc)
    s = np.sin(b.inc)
    yp = (v[1] * s + v[2] * c) * b.ab
    zp = v[2] * s - v[1] * c
    x, z = b.pair(t)
    return np.array(
        [
            np.hypot(xp + a * x, yp + a * z * c) / r
            for a, r in zip(b.ab * b.ratio * np.array([1, -1]), b.rad)
        ]
    ) + 100 * (zp < 0)


def stellar_light(b):
    rows = source("cmdisks.csv")
    # Use medians from eclipse profiles in the early training sectors only.
    return np.array(
        [
            [
                np.median(
                    [
                        float(r[x])
                        for r in rows
                        if r["geometry"] == b.name
                        and int(r["star"]) == k + 1
                        and int(r["sector"]) in sets["learn"]
                    ]
                )
                for x in ["light", "u"]
            ]
            for k in range(2)
        ]
    )


def profile(b, d, radius, light):
    return np.array(
        [
            1.0e6 * L * occult(q, R * re / r, u, 0.0)
            for (L, u), q, R, r in zip(light, d, np.broadcast_to(radius, (2,)), b.rad)
        ]
    )


def trajectory(b, a, q, sub=3, h=0.075):
    times = (a[:, 0, None] + ((np.arange(sub) + 0.5) / sub - 0.5) * 2 / 1440).ravel()
    return distances(b, times, start(b, q, h), h)


def lightcurve(b, a, light, q, sub=3, h=0.075):
    d = trajectory(b, a, q, sub, h)
    return profile(b, d, q[-1], light).reshape(2, len(a), sub).mean(2)


def optimize(b, a, light, seed, keep, nfev=55):
    ref = trends(a)
    base = loss(baseline(a)).sum()
    keep = np.array(keep)
    bounds = np.array(
        [
            [-140, -5, -0.07, -0.07, -1.6, -1.6, 0.45],
            [140, 5, 0.07, 0.07, 1.6, 1.6, 3.0],
        ]
    )
    scale = np.array([12, 0.45, 0.008, 0.008, 0.3, 0.3, 0.35])

    def expand(w):
        q = seed.copy()
        q[keep] = w
        return q

    def f(w):
        return ref(lightcurve(b, a, light, expand(w)).sum(0))

    def jac(w):
        v = f(w)
        ds = scale[keep] * 1e-4
        return np.array([(f(w + d) - v) / m for d, m in zip(np.diag(ds), ds)]).T

    r = least_squares(
        f,
        seed[keep],
        jac=jac,
        bounds=bounds[:, keep],
        x_scale=scale[keep],
        loss="soft_l1",
        f_scale=1.8,
        max_nfev=nfev,
        ftol=1e-6,
    )
    return base - loss(r.fun).sum(), expand(r.x), r.nfev


def search(b, a, light, allow):
    keep = [0, 1, 6]
    angles = [(0.0, 0.0)]
    if allow:
        keep += [4, 5]
        s = -np.cos(b.inc) * b.ab * (p / pb) ** (2 / 3) / b.rad[0]
        angles = [(s, 0.0), (0.55 * s, -0.35), (s, 0.35)]
    fits = []
    for i, x in angles:
        for dp in [0.0, -1.4]:
            seed = np.array([0.0, dp, 0.0, 0.0, i, x, 1.45])
            fits.append(optimize(b, a, light, seed, keep))
    return max(fits, key=lambda f: f[0])


def run():
    d = j.data("sap", 6)
    out = []
    part = []
    for b in stars:
        light = stellar_light(b)
        for label, sectors in [
            ("early", sets["learn"]),
            ("all", dates),
            ("omit26", [s for s in dates if s != 26]),
        ]:
            a = d[np.isin(d[:, 4], sectors)]
            for allow in [False, True]:
                tag = dict(
                    geometry=b.name, sample=label, group="tilt" if allow else "plane"
                )
                gain, q, n = search(b, a, light, allow)
                losses = lightcurve(b, d, light, q, 7)
                dif = loss(baseline(d)) - loss(trends(d)(losses.sum(0)))
                groups = {g: dif[np.isin(d[:, 4], v)].sum() for g, v in sets.items()}
                out.append(
                    dict(
                        **tag,
                        gain=gain,
                        nfev=n,
                        **groups,
                        **dict(zip(param, q)),
                        **dict(zip(statekeys, start(b, q))),
                    )
                )
                for s in dates:
                    m = d[:, 4] == s
                    part.append(
                        dict(
                            **tag,
                            sector=s,
                            n=int(m.sum()),
                            gain=dif[m].sum(),
                            a_peak=max(losses[0, m]),
                            b_peak=max(losses[1, m]),
                        )
                    )
                print(
                    b.name,
                    label,
                    tag["group"],
                    np.round(q[[0, 1, 4, 5, 6]], 3),
                    np.round(list(groups.values()), 1),
                    round(dif[d[:, 4] == 26].sum(), 2),
                    flush=True,
                )
                write("cmcrossing.csv", out)
                write("cmcrossparts.csv", part)


if __name__ == "__main__":
    run()
