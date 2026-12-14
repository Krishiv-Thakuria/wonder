"""Maximum of generalized sinusoid improvement over a linear nuisance model.
Calibration is conditional on independent residuals. Also scramble by observing year.
"""

from check_rv import data
import numpy as np


def statistic(t, y, e, kind="default", trials=2000):
    t = t - 2456000
    X = np.column_stack([np.ones(len(t)), t / 1000, t >= 1174])
    if kind == "annual":
        phase = t[:, None] * 2 * np.pi / 365.256 * np.arange(1, 6)
        X = np.column_stack([X, np.sin(phase), np.cos(phase)])
    if kind == "epochs":
        yr = np.floor((t + 100) / 365.25)
        X = np.column_stack(
            [t / 1000, np.eye(len(set(yr)))[np.unique(yr, return_inverse=True)[1]]]
        )
    X = X / e[:, None]
    Q = np.linalg.qr(X)[0]

    def detrend(M):
        return M - Q @ (Q.T @ M)

    z = detrend(y / e)
    # Search the same frequency range as the population screen with denser spacing.
    f = np.arange(1 / 80, 1 / 1.2, 1 / np.ptp(t) / 6)
    phi = 2 * np.pi * (t[:, None] * f)
    C = detrend(np.cos(phi) / e[:, None])
    C /= np.linalg.norm(C, axis=0)
    S = detrend(np.sin(phi) / e[:, None])
    S -= C * np.sum(C * S, axis=0)
    S /= np.linalg.norm(S, axis=0)

    def periodogram(B):
        return ((B @ C) ** 2 + (B @ S) ** 2) / np.sum(B**2, axis=1)[:, None]

    v = periodogram(z[None])[0]
    print(
        kind,
        "peak",
        1 / f[v.argmax()],
        v.max(),
        "at 72.3d",
        v[abs(1 / f - 72.3) < 0.3].max(),
        flush=True,
    )
    if kind != "default":
        return
    rng = np.random.default_rng(17970)
    for mode in ["permutation", "year_sign"]:
        vals = []
        groups = np.unique(np.floor((t + 100) / 365.25), return_inverse=True)[1]
        for i in range(0, trials, 50):
            if mode == "permutation":
                b = np.stack([rng.permutation(z) for _ in range(50)])
            else:
                b = z * rng.choice([-1.0, 1.0], size=(50, groups.max() + 1))[:, groups]
            vals.extend(periodogram(detrend(b.T).T).max(axis=1))
        print(
            mode,
            len(vals),
            sum(vals >= v.max()),
            np.percentile(vals, [90, 99, 100]),
            flush=True,
        )


if __name__ == "__main__":
    t, y, e = data()[:3]
    for m in ["epochs", "annual", "default"]:
        statistic(t, y, np.hypot(1.5, e), m)
