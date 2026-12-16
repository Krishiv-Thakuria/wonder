"""Cross-check one close-pair simulation in independent inertial coordinates."""

from k196timing import star, periods, epochs, pivot, source, np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def check():
    m = np.array([1.0, 3 / star, 0.5 / star])
    row = next(
        r
        for r in source("k196timing.csv")
        if r["trial_mass"] == "0.5" and r["b_mass"] == "3.0"
    )
    t = epochs + np.array([float(row[k]) for k in ["startb", "startx"]]) / 24
    p = periods + np.array([float(row[k]) for k in ["dpb", "dpx"]]) / 1440
    w = 2 * np.pi / p
    angle = w * (pivot - t)
    size = np.cbrt((1 + m[1:]) / (w * w))
    init = np.zeros((2, 3, 2))
    init[0, 1:] = np.array([size * np.sin(angle), size * np.cos(angle)]).T
    init[1, 1:] = np.array([size * w * np.cos(angle), -size * w * np.sin(angle)]).T
    init -= np.average(init, axis=1, weights=m)[:, None, :]

    def rate(time, y):
        pos, vel = y.reshape(2, 3, 2)
        dv = pos[None, :, :] - pos[:, None, :]
        gap = (dv**2).sum(2) + np.eye(3)
        acc = (dv * (m[None, :] * gap ** (-1.5))[:, :, None]).sum(1)
        return np.stack([vel, acc]).ravel()

    differences = []
    for end in [pivot - 780, pivot + 780]:
        result = solve_ivp(
            rate,
            (pivot, end),
            init.ravel(),
            rtol=2e-12,
            atol=2e-14,
            method="DOP853",
            dense_output=True,
        )
        assert result.success
        for v in source("k196centers_model.csv"):
            if v["trial_mass"] != "0.5" or v["b_mass"] != "3.0":
                continue
            expected = float(v["pred"])
            if (expected - pivot) * (end - pivot) < 0:
                continue
            col = 2 if v["name"] == "b" else 4

            def cross(q):
                z = result.sol(q)
                return z[col] - z[0]

            actual = brentq(cross, expected - 0.3, expected + 0.3)
            differences.append(abs(actual - expected) * 1440)
    print(
        "verified centers",
        len(differences),
        "largest disagreement in minutes",
        max(differences),
    )
    assert len(differences) == 132 and max(differences) < 0.02


if __name__ == "__main__":
    check()
