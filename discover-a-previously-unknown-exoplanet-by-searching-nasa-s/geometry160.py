"""Approximate circular transit geometry for TIC 160191930, profiling local baselines."""

from test160 import P, E, D, local, phot, np
from scipy.optimize import least_squares
from rapid import plt

radius = 1.88703
g = 10**4.11182 / 100
R = radius * 695700000
a = (g * (P * 86400 / (2 * np.pi)) ** 2 / R) ** (1 / 3)


def segments():
    data = [(s, v[:, 0], v[:, 2]) for s, v in local()] + [
        (s, t, y) for s, t, raw, y in phot()
    ]
    for s, t, y in data:
        step = np.median(np.diff(t))
        for n in np.unique(np.rint((t - E) / P)):
            dt = t - E - n * P
            m = abs(dt) < 0.17
            u, v = dt[m], y[m]
            if min(sum(u < -0.08), sum(u > 0.08), sum(abs(u) < 0.021)) < 0.018 / step:
                continue
            scale = 1.4826 * np.median(abs(v - np.median(v)))
            use = abs(v - np.median(v)) < 5 * scale
            u, v = u[use], v[use]
            X = np.array([1 + u * 0, u]).T
            yield s, n, u, v, scale, step, X, np.linalg.pinv(X)


def transit(t, k, b, limb):
    z = np.sqrt(b * b + (a * a - b * b) * np.sin(2 * np.pi * t / P) ** 2)
    # Circular overlap area and linear limb intensity at the midpoint of
    # the overlap along the line joining the two centers.
    u = np.clip((z * z + k * k - 1) / (2 * z * k), -1, 1)
    w = np.clip((z * z + 1 - k * k) / (2 * z), -1, 1)
    area = (
        k * k * np.arccos(u)
        + np.arccos(w)
        - np.sqrt(np.maximum(0, 4 * z * z - (z * z + 1 - k * k) ** 2)) / 2
    )
    mu = np.sqrt(np.maximum(0, 1 - ((z - k + np.minimum(1, z + k)) / 2) ** 2))
    return -1e6 * area / np.pi * (1 - limb + limb * mu) / (1 - limb / 3)


def model(data, limb=0.45):
    st = np.concatenate(
        [
            x[:, None] + step * np.linspace(-0.4, 0.4, 5)
            for s, n, x, y, scale, step, X, A in data
        ]
    )
    cycles = np.concatenate([x * 0 + n for s, n, x, *rest in data])

    def residual(theta, full=False):
        k, b, dt, dp = theta
        flux = transit(
            st - (dt + (cycles[:, None] - 150) * dp) / 1440, k, b, limb
        ).mean(axis=1)
        start = 0
        out = []
        for s, n, x, y, scale, step, X, A in data:
            curve = flux[start : start + len(x)]
            start += len(x)
            r = y - curve
            v = y - X @ (A @ r)
            out.append(
                (x - (dt + (n - 150) * dp) / 1440, v, scale)
                if full
                else (v - curve) / scale
            )
        return out if full else np.concatenate(out)

    return residual


def fit(data, limb=0.45):
    f = model(data, limb)
    lo = [0.001, 0.75, -35, -0.18]
    hi = [0.09, 1.08, 35, 0.18]
    fits = [
        least_squares(f, [k, b, 0, 0], bounds=(lo, hi), x_scale="jac", max_nfev=100)
        for k, b in [(0.015, 0.96), (0.04, 1.021)]
    ]
    res = min(fits, key=lambda z: z.cost)
    k, b, dt, dp = res.x
    print(
        "events",
        len(data),
        "u",
        limb,
        "fit",
        res.x.round(6),
        "radius Earth",
        round(k * radius * 109.1, 2),
        "duration h",
        round(
            P
            * 24
            / np.pi
            * np.arcsin(np.sqrt(((1 + k) ** 2 - b * b) / (a * a - b * b))),
            3,
        ),
        "delta chi2",
        round(np.sum(f([0.001, 1.05, 0, 0]) ** 2) - 2 * res.cost, 2),
        flush=True,
    )
    return res.x


if __name__ == "__main__":
    parts = list(segments())
    print("a/R", a)
    train = [q for q in parts if q[0] not in [29, 30, 69, 96]]
    test = [q for q in parts if q[0] in [29, 30, 69, 96]]
    params = fit(train)
    h = model(test)
    print(
        "test delta chi2 at train parameters",
        sum(h([0.001, 1.05, 0, 0]) ** 2) - sum(h(params) ** 2),
    )
    fit(test)
    for limb in [0.2, 0.65, 0.45]:
        best = fit(parts, limb)
    print("period, BTJD", P + best[3] / 1440, E + (best[2] - 150 * best[3]) / 1440)
    fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True, sharey=True)
    for axis, subset, color, title in zip(
        ax,
        [train, test],
        ["#14589d", "#137970"],
        ["Two-minute observations", "Separate full-frame observations"],
    ):
        pts = model(subset)(params, True)
        x = np.concatenate([p[0] for p in pts]) * 24
        y = np.concatenate([p[1] for p in pts])
        w = np.concatenate([p[0] * 0 + 1 / p[2] ** 2 for p in pts])
        for c in np.arange(-3, 3.01, 0.25):
            m = abs(x - c) < 0.125
            if m.any():
                axis.errorbar(
                    c,
                    np.average(y[m], weights=w[m]),
                    yerr=w[m].sum() ** -0.5,
                    fmt="o",
                    ms=4,
                    color=color,
                    capsize=2,
                )
        t = np.linspace(-3, 3, 600)
        axis.plot(
            t,
            transit(t / 24, *params[:2], 0.45),
            color="#d85427",
            lw=2,
            label="Fit to two-minute observations",
        )
        axis.axhline(0, color="gray", lw=0.5)
        axis.set_title(
            title + "   /   " + str(len(subset)) + " windows", loc="left", fontsize=11
        )
        axis.set_ylabel("Relative light (ppm)")
        axis.spines[["top", "right"]].set_visible(False)
    ax[0].legend(frameon=False, fontsize=9, loc="lower right")
    ax[1].set_xlabel("Hours from predicted center")
    fig.suptitle("TIC 160191930   /   9.09-day signal", fontsize=16)
    fig.tight_layout()
    fig.savefig("shape160.png", dpi=170)
