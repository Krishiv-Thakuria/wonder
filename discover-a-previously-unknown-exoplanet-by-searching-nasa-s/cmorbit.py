"""Inject a negligible-mass planet moving in the time-dependent field of both stars."""

from scipy.integrate import solve_ivp
from model6257 import occult
from cmclean import pb, ep, ab, rad, ratio, pi, ref, re, pos, fetch, np, write, Path
from cmscan import grid, fold, peaks
import math, sys, time
from functools import partial


def motion(t, v):
    # unit separation, days. z points to observer. Stellar orbit in x,z plane.
    x, y, z, dx, dy, dz = v
    phase = (t - ep) * (2 * math.pi / pb)
    s, c = math.sin(phase), math.cos(phase)
    a = x + ratio[0] * s
    b = z + ratio[0] * c
    h = x - ratio[1] * s
    g = z - ratio[1] * c
    fac = -((2 * math.pi / pb) ** 2)
    f = fac * ratio[1] * (a * a + b * b + y * y) ** -1.5
    j = fac * ratio[0] * (h * h + g * g + y * y) ** -1.5
    return (dx, dy, dz, f * a + j * h, (f + j) * y, f * b + j * g)


def crossing(t, v):
    return v[0]


crossing.direction = 1


def simulate(period, offset, impact=0.15):
    r = (period / pb) ** (2 / 3)
    # Start near a circular orbit in the binary's averaged quadrupole potential.
    speed = 2 * pi / pb * r ** (-0.5) * np.sqrt(1 + 0.75 * ratio.prod() / r**2)
    y = impact * rad[0] / ab
    start = 1710.0 + offset
    sol = solve_ivp(
        motion,
        (start, 3700),
        [0, y, np.sqrt(r * r - y * y), speed, 0, 0],
        method="DOP853",
        dense_output=True,
        events=crossing,
        rtol=2.0e-10,
        atol=2.0e-12,
        max_step=0.24,
    )
    assert sol.success
    times = sol.t_events[0]
    assert len(times) > 35 and np.all(sol.sol(times)[2] > 0)
    i = np.arange(len(times))
    pre = times < 2960.0
    p, e = np.polyfit(i[pre], times[pre], 1)
    residual = times - e - p * i
    e += np.rint((ref - e) / p) * p
    return sol, dict(
        kepler_scale=period,
        offset=offset,
        impact=impact,
        mean_p=p,
        mean_e=e,
        crossings=len(times),
        rms_min=1440 * residual[pre].std(),
        max_later_min=1440 * abs(residual[~pre]).max(),
    )


def attenuation(t, sol, radius):
    out = np.zeros(len(t))
    # Subdivide only samples where the planet is near these stars on the sky.
    x, y, z = sol.sol(t)[:3]
    use = (z > 0) & (abs(x) < 0.68)
    if not use.any():
        return out
    u = t[use, None] + np.arange(-2, 3)[None, :] / 3600
    a, b, c = sol.sol(u.ravel())[:3]
    for star, r, light in zip(pos(u.ravel()), rad, (0.545, 0.455)):
        gap = np.hypot(a - star, b) * ab / r
        transit = occult(gap, re * radius / r, 0.45, 0.0)
        out[use] += light * transit.reshape(u.shape).mean(1) * 1.0e6
    return out


trials = [(5.349, 0.89), (8.723, 1.12), (14.536, 3.48), (26.082, 1.731)]


def run(full):
    results = []
    records = []
    for period, offset in trials:
        start = time.monotonic()
        sol, r = simulate(period, offset)
        print(
            "orbit",
            period,
            np.round([r["mean_p"], r["rms_min"], r["max_later_min"]], 5),
            flush=True,
        )
        p, e = r["mean_p"], r["mean_e"]
        bank = grid()
        if not full:
            bank = bank[abs(bank / p - 1) < 0.002]
        for radius in [1.25] if full else [1.0, 1.25]:
            a, info = fetch(
                "search", plant=partial(attenuation, sol=sol, radius=radius)
            )
            from cmclean import phase_clean

            vals = fold(phase_clean(a), 1, bank)
            # Local grid is a geometry check. A full search ranks over all periods.
            v = peaks(1, bank, vals)
            picks = [
                u
                for u in v
                if u["sign"] == 1
                and abs(u["p"] / p - 1) < 0.0004
                and abs((u["e"] - e + p / 2) % p - p / 2) < u["d"]
            ]
            best = picks[0] if picks else {}
            out = dict(
                **r,
                radius=radius,
                trials=len(bank),
                rank=best.get("rank", 0),
                score=best.get("z", 0),
                p=best.get("p", 0),
                e=best.get("e", 0),
                peak=v[0]["z"],
            )
            print(
                radius,
                out["rank"],
                round(out["score"], 2),
                round(v[0]["z"], 2),
                round(time.monotonic() - start, 1),
                flush=True,
            )
            results.append(out)
            records.extend([dict(truth=p, radius=radius, **u) for u in v])
        tag = "cmphysics" if full else "cmlocal"
        write(tag + ".csv", results)
        write(tag + "_peaks.csv", records)


if __name__ == "__main__":
    run("--full" in sys.argv)
