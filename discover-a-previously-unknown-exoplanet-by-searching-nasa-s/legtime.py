"""Velocity-only timing region for a circular, transiting interpretation of the weak HD 156668 wave."""

import numpy as np
from scipy.optimize import minimize_scalar

from legorbit import groups, project, sample, write


def fit(star="156668", prefix="leg", width=0.04):
    old = groups("legprior.csv")[star]
    data = [
        sample(groups("leg" + inst + ".csv")[star], old, inst) for inst in ["j", "apf"]
    ]
    pred = groups("legpred.csv")[star][2]
    p0 = float(pred["period"])

    def describe(p, c, d):
        k = np.hypot(c, d)
        mid = np.arctan2(c, -d) * p / (2 * np.pi)
        # Center near BJD 2459500 for an edge-on circular orbit.
        return np.array([p, k, mid + 2455000 + np.rint((4500 - mid) / p) * p])

    original = describe(p0, float(pred["cos"]), float(pred["sin"]))
    print("initial", original)
    chunks = []
    for t, w, q, y, s in data:
        scale = np.linalg.norm(y) / np.sqrt(len(y) - q.shape[1])
        chunks.append((t, w / scale, q, y / scale))
    t = np.concatenate([a[0] for a in chunks])
    y = np.concatenate([a[3] for a in chunks])

    def design(p):
        vals = []
        for v, w, q, _ in chunks:
            x = 2 * np.pi * v / p
            vals.append(
                project(w[:, None] * np.column_stack([np.cos(x), np.sin(x)]), q)
            )
        return np.vstack(vals)

    def solve(p):
        x = design(p)
        c = np.linalg.lstsq(x, y, rcond=None)[0]
        return x, c, (x @ c) @ y

    g = minimize_scalar(
        lambda p: -solve(p)[2],
        bounds=(p0 - width, p0 + width),
        method="bounded",
        options={"xatol": 1.0e-11},
    )
    p = g.x
    x, c, power = solve(p)
    estimate = describe(p, *c)
    # Local linearization, cluster residuals over the same 28-day calendar blocks.
    dx = (design(p + 1.0e-6) - design(p - 1.0e-6)) @ c / 2.0e-6
    X = np.column_stack((dx, x))
    u = np.linalg.pinv(X) * (y - x @ c)[None, :]
    block = np.floor(t / 28).astype(int)
    scores = np.stack([u[:, block == b].sum(1) for b in np.unique(block)])
    rng = np.random.default_rng(38545)
    dp, dc, dd = (rng.choice([-1, 1], size=(8192, len(scores))) @ scores).T
    samples = describe(p + dp, c[0] + dc, c[1] + dd)
    delta = samples - estimate[:, None]
    delta[2] = (delta[2] + p / 2) % p - p / 2
    print("combined", estimate, "cluster scatter", np.std(delta, axis=1))
    v = groups("legstars.csv")[star][0]
    radius, mass, teff = map(float, (v["radius"], v["mass"], v["teff"]))
    a = (mass * (p / 365.25) ** 2) ** (1 / 3)
    ratio = radius * 0.00465047 / a
    duration = 24 * p / np.pi * np.arcsin(ratio)
    print(
        "AU, hours, M sin i in Earths, K (zero albedo, full redistribution)",
        a,
        duration,
        estimate[1] / 0.08946 * mass ** (2 / 3) * (p / 365.25) ** (1 / 3),
        teff * np.sqrt(0.5 * ratio),
    )
    field = []
    for tag, params, sig in [
        ("Keck", original, [""] * 3),
        ("combined", estimate, np.std(delta, axis=1)),
    ]:
        field.append(
            dict(
                fit=tag,
                period=params[0],
                amplitude=params[1],
                bjd=params[2],
                scatter_p=sig[0],
                scatter_k=sig[1],
                scatter_tc=sig[2],
                central_hours=duration,
            )
        )
    write(prefix + "time.csv", field)
    # Preserve the covariance between period and phase for a timing bank. Each row has equal weight.
    wave = estimate[:, None] + delta
    write(
        prefix + "bank.csv",
        [
            dict(period=px, epoch=ex - 2457000)
            for px, ex in zip(wave[0, ::4], wave[2, ::4])
        ],
    )


if __name__ == "__main__":
    fit()
