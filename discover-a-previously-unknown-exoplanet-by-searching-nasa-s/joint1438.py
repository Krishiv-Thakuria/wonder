"""Fit both velocity instruments with an eccentric outer signal and three fixed phases."""

from rv1438 import np, load, signal, P, E
from scipy.optimize import least_squares
from measure import write


def keplerian(t, x):
    period, epoch, e, degrees = x
    w = np.deg2rad(degrees)
    v = np.pi / 2 - w
    ecc = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(v / 2), np.sqrt(1 + e) * np.cos(v / 2))
    mean = 2 * np.pi * (t - epoch) / period + ecc - e * np.sin(ecc)
    ecc = mean.copy()
    for _ in range(10):
        ecc -= (ecc - e * np.sin(ecc) - mean) / (1 - e * np.cos(ecc))
    v = 2 * np.arctan2(
        np.sqrt(1 + e) * np.sin(ecc / 2), np.sqrt(1 - e) * np.cos(ecc / 2)
    )
    return np.cos(v + w) + e * np.cos(w)


def solve(a, b, mode, omit=None):
    t, y, err = np.vstack([a, b]).T
    group = np.arange(len(t)) >= len(a)
    keep = np.ones(len(t), bool)
    if omit is not None:
        keep = np.floor(t) != omit
    s = np.hypot(err, np.where(group, 5.0, 4.4))
    h = signal(t)
    if mode == "refined":
        h = signal(t, 2.461786288590368, 2668.781903926076)

    def residual(x, model=False):
        k, kb, kc, kd, g1, g2 = x[:6]
        drift = keplerian(t, x[6:])
        calc = (
            k * h
            + kb * signal(t, 5.139670, 1683.6256)
            + kc * signal(t, 9.428089, 1689.9136)
            + kd * drift
            + np.where(group, g2, g1)
        )
        return calc if model else ((calc - y) / s)[keep]

    y = y - np.where(group, np.median(y[group]), np.median(y[~group]))
    sol = least_squares(
        residual,
        [0, 3.8, 3.5, 35, 0, 0, 2776, 3267, 0.25, 18],
        x_scale="jac",
        bounds=(
            [-40, -40, -40, 0, -200, -200, 1300, 3000, 0, -170],
            [40, 40, 40, 160, 200, 200, 5500, 3500, 0.8, 170],
        ),
        loss="soft_l1" if mode == "robust" else "linear",
    )
    err = np.sqrt(np.diag(np.linalg.pinv(sol.jac.T @ sol.jac)))
    return dict(
        k=sol.x[0],
        err=err[0],
        b=sol.x[1],
        c=sol.x[2],
        outer=sol.x[3],
        days=sol.x[6],
        ecc=sol.x[8],
        chisq=sol.fun @ sol.fun,
        n=sum(keep),
    )


if __name__ == "__main__":
    a, d, b = load()
    rows = []
    for instrument, series in [("DRS", a), ("SERVAL", d)]:
        for mode in ("nominal", "refined", "robust"):
            r = solve(series, b, mode)
            print(instrument, mode, *np.round(list(r.values()), 3), flush=True)
            rows.append(dict(instrument=instrument, mode=mode, omit="", **r))
        k = []
        for t in np.unique(np.floor(np.r_[series[:, 0], b[:, 0]])):
            r = solve(series, b, "nominal", t)
            rows.append(dict(instrument=instrument, mode="omit", omit=t, **r))
            k.append(r["k"])
        print("night range", min(k), max(k), flush=True)
    write("joint1438.csv", rows)
