"""Independent force calculation in inertial coordinates. Used only as a numerical check."""

import cmthree as m
from cmthree import np, mu, inc, ratio, jupiter
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def simulate(row, data, mj):
    assert len(set(v["sector"] for v in data)) == 1
    dates = np.array([float(v["expected"]) for v in data])
    start = dates[0] - 0.6
    initial = m.trajectory(np.array([start]), m.array(row, m.statekeys), 0.025)[0]

    def run(q):
        inner = m.state(start)
        outer = initial * (1 + q) ** (1 / 3)
        a = np.array(
            [
                (-ratio[0] * inner - q / (1 + q) * outer),
                ratio[1] * inner - q / (1 + q) * outer,
                outer / (1 + q),
            ]
        )
        masses = np.array([ratio[1], ratio[0], q])
        assert np.max(abs(masses @ a)) < 1.0e-13

        def rhs(t, s):
            x = s.reshape(3, 6)
            z = x[:, :3]
            r = z[None] - z[:, None]
            d = np.sqrt(np.sum(r * r, axis=-1)) + np.eye(3)
            return np.column_stack(
                [x[:, 3:], mu * np.sum((masses / d**3)[:, :, None] * r, axis=1)]
            ).ravel()

        sol = solve_ivp(
            rhs,
            [0, dates[-1] - start + 0.12],
            a.ravel(),
            rtol=3e-12,
            atol=2e-14,
            method="DOP853",
            dense_output=True,
        )
        assert sol.success
        sight = np.array([0.0, -np.cos(inc), np.sin(inc)])

        def measure(t):
            x = sol.sol(t).reshape(3, 6)
            sep = x[1] - x[0]
            v = sep[3:]
            r = sep[:3]
            return r @ v - (r @ sight) * (v @ sight)

        out = []
        for t in dates - start:
            hit = brentq(measure, t - 0.025, t + 0.025, xtol=1.0e-14)
            centers = sol.sol(hit).reshape(3, 6)
            center = masses[:2] @ centers[:2, :3]
            out.append([(hit - t) * 86400, -(center @ sight) * m.distance])
        return np.array(out)

    return run(mj * jupiter) - run(0.0)


if __name__ == "__main__":
    row = dict(m.fits())["plane_sap6"]
    data = m.sample()
    sectors = sorted({int(v["sector"]) for v in data})
    for s in [sectors[0], sectors[len(sectors) // 2], sectors[-1]]:
        k = [v for v in data if int(v["sector"]) == s]
        for mj in [1.0, 13.0, 30.0]:
            a = simulate(row, k, mj)
            b = m.predictions(row, k, mj)[:, :2]
            delta = np.max(abs(a - b), axis=0)
            print(s, len(k), mj, *delta, flush=True)
            assert delta[0] < 0.002 and delta[1] < 1.0e-5
