"""Kepler-47 benchmark. Newtonian dynamics using the barycentric state in
Orosz et al. 2019 AJ 157 174 (https://arxiv.org/pdf/1904.07255, printed page 53).
Only the numerical initial conditions enter the integration.
"""

from pathlib import Path
import numpy as np
import requests
from scipy.integrate import solve_ivp
from beatlist import write

# Columns: A B inner middle outer. Rows: mass (solar), x y z (AU), vx vy vz (AU/d).
state = np.array(
    [
        [
            9.573912601143495e-01,
            3.416626576742950e-01,
            6.208164703811071e-06,
            5.711706000000001e-05,
            9.530601983442541e-06,
        ],
        [
            2.092317942847221e-02,
            -5.866162141774457e-02,
            1.302102743834203e-01,
            2.398289447308760e-01,
            -3.872087634688049e-01,
        ],
        [
            -1.364205200783173e-05,
            3.791628623967441e-05,
            8.812713793817102e-04,
            8.391663271667140e-04,
            5.540095504781927e-03,
        ],
        [
            -1.988193746560007e-03,
            5.649120240556342e-03,
            2.500211844794519e-01,
            -6.478290001132635e-01,
            9.270974333301998e-01,
        ],
        [
            1.350420386068420e-03,
            -3.786681230811973e-03,
            -3.299902928667536e-02,
            2.207346827176963e-02,
            -1.773342551338714e-02,
        ],
        [
            1.239137665559171e-04,
            -3.471736278879929e-04,
            1.256761297656883e-04,
            -3.936013341278077e-04,
            4.205823582940745e-04,
        ],
        [
            1.835286133723581e-02,
            -5.142910738078619e-02,
            1.739447523236208e-02,
            8.701783937203954e-03,
            -7.191666020340975e-03,
        ],
    ]
)
ref = 132.0  # BKJD
G = 0.01720209895**2


def table():
    f = Path("47t0.tsv")
    if not f.is_file():
        z = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "J/AJ/157/174/table2",
                "-out.all": "1",
                "-out.max": "200",
            },
            timeout=60,
        )
        z.raise_for_status()
        f.write_bytes(z.content)
    rows = [l.split("\t") for l in f.read_text().splitlines() if "\ti\t" in l]
    assert len(rows) == 31
    return np.array([float(r[7]) + 167 for r in rows])


def integrate():
    m = state[0]
    rel = state[1:, 2] - state[1:, :2] @ m[:2] / m[:2].sum()
    gm = G * sum(m[:3])
    sma = 1 / (2 / np.linalg.norm(rel[:3]) - rel[3:] @ rel[3:] / gm)
    period = 2 * np.pi * np.sqrt(sma**3 / gm)

    def rhs(t, y):
        pos, vel = y.reshape((2, 5, 3))
        disp = pos[None, :, :] - pos[:, None, :]
        d2 = (disp**2).sum(2) + np.eye(5)
        acc = ((G * m[None, :] / d2**1.5)[:, :, None] * disp).sum(1)
        return np.r_[vel.flatten(), acc.flatten()]

    def closest(t, y):
        pos, vel = y.reshape((2, 5, 3))
        return (pos[2, :2] - pos[0, :2]) @ (vel[2, :2] - vel[0, :2])

    closest.direction = 1
    solution = solve_ivp(
        rhs,
        (ref, 1592),
        state[1:].reshape(2, 3, 5).transpose(0, 2, 1).flatten(),
        method="DOP853",
        rtol=1.0e-12,
        atol=1.0e-14,
        events=closest,
        max_step=0.5,
    )
    assert solution.success
    front = solution.y_events[0][:, 8] > solution.y_events[0][:, 2]
    events = solution.y_events[0]
    close = np.linalg.norm(events[:, 6:8] - events[:, :2], axis=1) < 0.0045
    tt = solution.t_events[0][front & close]
    assert len(tt) == 31
    return period, tt


def run():
    p, t = integrate()
    lit = table()
    slope, origin = np.polyfit(np.arange(len(t)), t, 1)
    print("instantaneous period", p, "mean crossing interval", slope, "offset", origin)
    err = (t - lit) * 1440
    print(
        len(lit),
        "crossings, median/max absolute difference [minutes]",
        np.median(abs(err)),
        max(abs(err)),
    )
    write(
        "cbgravity.csv",
        [
            dict(cycle=i + 1, gravity_bkjd=x, model_diff_min=r)
            for i, (x, r) in enumerate(zip(t, err))
        ],
    )


if __name__ == "__main__":
    run()
