"""Standalone integration of the original S56 prediction using only NumPy and SciPy."""

from cmreview import read, np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

# Units are days and the relative binary semimajor axis. See CMORBIT.md.
pb = 1.268390011
mass2 = 0.2136 / (0.2307 + 0.2136)
incl = np.deg2rad(89.96)
omega = np.deg2rad(119.0)
eb = 0.0038
w = 2 * np.pi / pb
epoch = 2318.6929101769497 + 20 * 27.93320342473216
E0 = 2 * np.arctan(np.sqrt((1 - eb) / (1 + eb)) * np.tan((np.pi / 2 - omega) / 2))
mu0 = E0 - eb * np.sin(E0)
radii = [0.2638, 0.2458]
fractions = [0.545, 0.455]
nodes, weights = np.polynomial.legendre.leggauss(128)


def stars(dt):
    mean = mu0 + w * ((epoch - 1738.66065) + dt)
    E = mean
    for _ in range(4):
        E = E - (E - eb * np.sin(E) - mean) / (1 - eb * np.cos(E))
    a, b = np.cos(E) - eb, np.sqrt(1 - eb**2) * np.sin(E)
    x = -a * np.cos(omega) + b * np.sin(omega)
    z = a * np.sin(omega) + b * np.cos(omega)
    v = np.stack((x, 0 * x, z), axis=-1)
    return -mass2 * v, (1 - mass2) * v


def motion(dt, state):
    r = state[:3]
    a, b = stars(dt)
    x, y = a - r, b - r
    force = (
        w
        * w
        * (
            (1 - mass2) * x / np.linalg.norm(x) ** 3
            + mass2 * y / np.linalg.norm(y) ** 3
        )
    )
    return np.concatenate([state[3:], force])


def separation(dt, orbit, index):
    d = orbit(dt)[:3].T - stars(dt)[index]
    projected = np.hypot(d[..., 0], d[..., 1] * np.sin(incl) + d[..., 2] * np.cos(incl))
    front = d[..., 2] * np.sin(incl) > d[..., 1] * np.cos(incl)
    return np.where(front, projected * 3.7612 / radii[index], 100.0)


def obscured(z, k):
    # Integrate over parallel strips of the stellar disk. Each strip is
    # bounded by the nearer of the planet and stellar limbs.
    result = np.zeros_like(z)
    good = z < 1 + k
    if not np.any(good):
        return result
    d = z[good, None]
    left = d - k
    right = np.minimum(1.0, d + k)
    cross = np.clip((1 + d * d - k * k) / (2 * np.maximum(d, 1.0e-16)), left, right)
    for a, b in [(left, cross), (cross, right)]:
        x = (a + b) / 2 + (b - a) / 2 * nodes
        r2 = np.maximum(1.0e-20, 1 - x * x)
        h = np.sqrt(np.clip(k * k - (x - d) ** 2, 0, r2))
        integrated = 1.1 * h + 0.45 * (
            h * np.sqrt(np.maximum(0, r2 - h * h))
            + r2 * np.arcsin(np.minimum(h / np.sqrt(r2), 1.0))
        )
        result[good] += (
            (b - a) / 2 * (integrated * weights).sum(1, keepdims=True)
        ).ravel() / (np.pi * 0.85)
    return result


def run():
    row = next(r for r in read("cmshape.csv") if r["key"] == "sap" and r["way"] == "1")
    state = [float(row[k]) for k in ("x", "y", "z", "vx", "vy", "vz")]
    radius = float(row["earth"]) * 0.009158
    fit = solve_ivp(
        motion,
        (0.0, -30.0),
        state,
        method="DOP853",
        rtol=2e-12,
        atol=2e-14,
        max_step=0.05,
        dense_output=True,
    )
    assert fit.success
    orbit = fit.sol
    # Locate crossings without using the listed S56 transit times.
    t = np.linspace(-28.6, -27.3, 6001)
    for test in [0, 1973, 6000]:
        for j in (0, 1):
            np.testing.assert_allclose(
                stars(t)[j][test], stars(float(t[test]))[j], atol=1e-11
            )
    peaks = []
    for j in range(2):
        z = separation(t, orbit, j)
        for i in (
            np.where((z[1:-1] < z[:-2]) & (z[1:-1] < z[2:]) & (z[1:-1] < 1))[0] + 1
        ):
            u = minimize_scalar(
                lambda a: float(separation(a, orbit, j)),
                bounds=(t[i - 1], t[i + 1]),
                method="bounded",
                options={"xatol": 1e-10},
            )
            peaks.append((u.x + epoch, j + 1, u.fun))
    assert len(peaks) == 2
    for when, j, b in sorted(peaks):
        print(
            "Star",
            j,
            "minimum projected distance BTJD",
            round(when, 7),
            "impact parameter",
            round(b, 4),
        )
    rows = [r for r in read("cmreviewdata.csv") if r["sector"] == "56"]
    sub = (
        np.array([float(r["time"]) - epoch for r in rows])[:, None]
        + np.arange(-2, 3) / 3600
    )
    pred = sum(
        fractions[j] * obscured(separation(sub.ravel(), orbit, j), radius / radii[j])
        for j in range(2)
    )
    pred = 1e6 * pred.reshape(sub.shape).mean(1)
    published = np.array([float(r["forward"]) for r in rows])
    print(
        "Largest deviation from the archived forecast, ppm", abs(pred - published).max()
    )
    for part in ["1", "2"]:
        hit = (pred > 800) & np.array([r["part"] == part for r in rows])
        print(part, hit.sum(), round(pred[hit].mean(), 2))
    np.testing.assert_array_equal(pred > 800, published > 800)
    np.testing.assert_allclose(pred, published, atol=1.0)


if __name__ == "__main__":
    run()
