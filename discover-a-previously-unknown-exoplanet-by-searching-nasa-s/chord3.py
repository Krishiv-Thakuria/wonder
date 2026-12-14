"""Approximate circular transit geometry, with event bootstrap."""

from fast3 import *
from scipy.optimize import least_squares


nodes, weights = np.polynomial.legendre.leggauss(40)


def deficit(t, k, b, tc, ar):
    # Integrate limb intensity over occulted arcs of stellar annuli.
    z = np.sqrt(
        b * b + (ar * ar - b * b) * np.sin(2 * np.pi * (t - tc) / (24 * P)) ** 2
    )[:, None]
    lo = z - k
    span = np.clip(1 - lo, 0, 2 * k)
    r = lo + 0.5 * span * (1 + nodes)
    angle = np.arccos(np.clip((r * r + z * z - k * k) / (2 * r * z), -1, 1))
    mu = np.sqrt(np.maximum(0, 1 - r * r))
    intensity = 1 - 0.4 * (1 - mu) - 0.24 * (1 - mu) ** 2
    return (
        1e6
        * np.sum(weights * angle * span * r * intensity, axis=1)
        / (np.pi * (1 - 0.4 / 3 - 0.24 / 6))
    )


def model(t, r, ar):
    k, b, tc, off, slope = r
    return (
        deficit((t[:, None] + np.arange(-1.5, 2) / 60).ravel(), k, b, tc, ar)
        .reshape(-1, 4)
        .mean(1)
        + off
        + slope * t
    )


def solve(t, y, ar):
    fit = least_squares(
        lambda r: model(t, r, ar) - y,
        [0.011, 0.978, 0.0, 0.0, 0.0],
        bounds=([0.001, 0.5, -0.35, -300, -300], [0.06, 1.01, 0.35, 300, 300]),
        x_scale="jac",
        max_nfev=250,
    )
    k, b, tc, *_ = fit.x
    dur = (
        24
        * P
        / np.pi
        * np.arcsin(np.sqrt(max(0, (1 + k) ** 2 - b * b) / (ar * ar - b * b)))
    )
    return np.array([k, b, tc * 60, dur * 60])


if __name__ == "__main__":
    a = read()
    q = events(a)
    # Four minute bins across the central three hours
    t = np.arange(-22, 23) / 15
    profiles = []
    for n, u, r in q:
        ii = np.rint(u * 15)
        if min(sum(ii == i) for i in range(-22, 23)) < 1:
            continue
        profiles.append([-r[ii == i, 0].mean() for i in range(-22, 23)])
    profiles = np.array(profiles)
    print("complete windows", len(profiles), flush=True)
    ar = (10**4.34 / 100 * (P * 86400 / (2 * np.pi)) ** 2 / (1.095 * 6.957e8)) ** (
        1 / 3
    )
    print("scaled axis", ar)
    avg = profiles.mean(0)
    for h in [0.85, 1, 1.15]:
        print("scale", h, solve(t, avg, ar * h), flush=True)
    rng = np.random.default_rng(303)
    reps = np.array(
        [
            solve(
                t, profiles[rng.integers(len(profiles), size=len(profiles))].mean(0), ar
            )
            for j in range(300)
        ]
    )
    print("bootstrap", np.percentile(reps, [16, 50, 84], axis=0))
    print(
        "radius Earth",
        np.percentile(reps[:, 0] * 1.095 * 109.1, [16, 50, 84]),
        "Teq",
        5782 / np.sqrt(2 * ar),
    )
