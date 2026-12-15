"""Check the projected-window fit against direct least squares on an irregular calendar."""

from cbphase import np, project, start, dt, widths, adjust
from scipy.optimize import brentq


def run():
    rng = np.random.default_rng(263)
    t = 120 + np.arange(0, 15, 0.02043)
    t = t[rng.random(len(t)) > 0.08]
    theta = (t - 120) * 2 * np.pi / 6.31
    sine = np.sin(theta) * 6.31 / (2 * np.pi)
    cosine = np.cos(theta)
    y = rng.normal(0, 110, (len(t), 2)) + np.column_stack(
        ((t - 125) ** 2 * 55, (t - 128) * 37)
    )
    total = 0
    for speed in [0, 0.4625, 0.825]:
        x = t + speed * sine
        q, pix, f = next(project([(0, t, sine, cosine, y)], speed))
        for j, d in enumerate(widths):
            for k in np.flatnonzero(f[j, :, 2] > 0)[::4]:
                mid = start + dt * pix[k]
                keep = (x >= mid - 2.45 * d) & (x <= mid + 2.45 * d)
                a = t[keep] - mid
                template = -np.clip((0.5 - abs(x[keep] - mid) / d) / 0.18, 0, 1)
                X = np.column_stack((np.ones(sum(keep)), a, a * a, template))
                params = np.linalg.lstsq(X, y[keep], rcond=None)[0][-1]
                info = 1 / np.linalg.inv(X.T @ X)[-1, -1]
                assert np.allclose(f[j, k, :2], params, rtol=0, atol=1.0e-7)
                assert abs(f[j, k, 2] - info) < 1.0e-7
                exact = brentq(
                    lambda s: (
                        s
                        + speed
                        * 6.31
                        / (2 * np.pi)
                        * np.sin((s - 120) * 2 * np.pi / 6.31)
                        - mid
                    ),
                    mid - 2,
                    mid + 2,
                )
                assert min(abs(t - exact)) < 0.025
                total += 1
    print("Projected fits verified", total)
    repeated = np.zeros((6000, 3))
    repeated[::2, 2] = 1
    repeated[::2, :2] = np.tile(rng.normal(size=(150, 2)), (20, 1))
    adjust(repeated, 6)
    assert np.max(abs(repeated[:, :2])) < 1.0e-8
    print("Exactly repeating flux removed")


if __name__ == "__main__":
    run()
