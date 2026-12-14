"""Seasonal sensitivity for an already selected period. All models use both HARPS offsets."""

from dace_velocity import *


def check(z):
    t, y, e = z[:3]
    e = np.hypot(e, 1.25)
    # Seasons centered on opposition, boundaries in April.
    season = np.floor((t - 51635) / 365.25)
    base = np.column_stack([np.ones(len(t)), t > 57174, (t - t.mean()) / 1000])

    def pair(p):
        w = 2 * np.pi * t / p
        return np.column_stack([np.sin(w), np.cos(w)])

    def solve(mat, train, y):
        return np.linalg.lstsq((mat / e[:, None])[train], (y / e)[train], rcond=None)[0]

    def test(mat):
        residual = np.zeros(len(t))
        for s in np.unique(season):
            i = season != s
            residual[~i] = (y[~i] - mat[~i] @ solve(mat, i, y)) / e[~i]
        pred = np.sum(residual**2)
        fit = np.sum(((y - mat @ solve(mat, slice(None), y)) / e) ** 2)
        return np.round([fit, pred], 2)

    print("fit and withheld sum of squares")
    for m in [
        base,
        np.column_stack([base, pair(72.30)]),
        np.column_stack([base, pair(73.05)]),
        np.column_stack([base, pair(40.57)]),
    ]:
        print(test(m))
    annual = np.column_stack([base, *[pair(365.25 / i) for i in range(1, 6)]])
    print(
        "annual only and with 72.30",
        test(annual),
        test(np.column_stack([annual, pair(72.30)])),
    )

    # Sensitivity if the signal really were a 72.3-day sinusoid.
    def residual(m, v):
        return v - m @ solve(m, slice(None), v)

    B = pair(72.30)
    theta = solve(np.column_stack([base, B]), slice(None), y)[-2:]
    for mat in [base, annual]:
        print(
            "remaining weighted signal norm",
            round(np.linalg.norm(residual(mat, B @ theta) / e), 2),
        )
    # Check how stable the amplitude and phase are between time blocks.
    for keep in [t < 57174, t > 57174, t > 54000]:
        mat = np.column_stack([base, B])
        h = solve(mat, keep, y)[-2:]
        print(
            "n, amplitude and phase",
            sum(keep),
            np.round([np.linalg.norm(h), np.arctan2(h[1], h[0])], 3),
        )


if __name__ == "__main__":
    for z in read():
        check(z)
