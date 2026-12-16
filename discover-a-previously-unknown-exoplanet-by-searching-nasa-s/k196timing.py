"""Can a nearly circular coplanar pair keep both measured periods and times?"""

from daypairs import meta, np, write, source
from astropy.constants import M_earth, M_sun
from pathlib import Path
import ctypes
from scipy.optimize import root


lib = ctypes.CDLL(str(Path("k196force.so").resolve())).integrate
d = ctypes.c_double
arr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.argtypes = [
    d,
    d,
    arr,
    d,
    ctypes.c_int,
    arr,
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),
]
lib.restype = d
candidate, planets, _ = meta("6587002")
star = float(planets[0]["m"]) * M_sun.value / M_earth.value
periods = np.array([float(planets[0]["p"]), float(candidate["p"])])
epochs = np.array([float(planets[0]["t"]), float(candidate["e"])])
pivot = 842.0
cycles = [np.arange(-34, 35), np.arange(-31, 32)]
wanted = [e + p * n for e, p, n in zip(epochs, periods, cycles)]
observed = [
    {
        int(v["cycle"])
        for v in source("k196events.csv")
        if v["name"] == name and v["how"] == "linear"
    }
    for name in ["b", "trial"]
]


def orbit(params, masses, step=0.06):
    # Scaled parameters are deviations of the initial two-body epochs (hours) and periods (minutes).
    epoch = epochs + params[:2] / 24
    per = periods + params[2:] / 1440
    omega = 2 * np.pi / per
    radius = ((1 + masses / star) / omega**2) ** (1 / 3)
    theta = (pivot - epoch) * omega
    pos = np.column_stack([np.sin(theta), np.cos(theta)]) * radius[:, None]
    vel = np.column_stack([np.cos(theta), -np.sin(theta)]) * (omega * radius)[:, None]
    state = np.r_[pos.ravel(), vel.ravel()]
    return integrated(masses, state, radius, step)


def integrated(masses, state, radius, step):
    data = np.zeros((2, 128))
    counts = np.zeros(2, dtype=np.int32)
    closest = lib(*(masses / star), state, step, int(780 / step), data, counts)
    assert closest > 0 and counts.min() > 50
    offsets = []
    trend = []
    for j, n in enumerate(cycles):
        times = np.sort(data[j, : counts[j]]) + pivot
        start = np.argmin(abs(times - epochs[j]))
        if start + n.min() < 0 or start + n.max() >= counts[j]:
            raise ValueError("crossing count")
        dt = times[start + n] - wanted[j]
        offsets.append(dt * 1440)
        trend.append((dt.mean() * 24, dt @ n / (n @ n) * 1440))
    return np.array(trend).T.ravel(), offsets, closest / radius.mean()


def solve(guess, mass):
    try:

        def f(x):
            return orbit(x, mass)[0]

        r = root(
            f, guess, method="hybr", options=dict(xtol=1.0e-7, eps=1.0e-9, maxfev=70)
        )
        return r.x, max(abs(f(r.x)))
    except (AssertionError, ValueError):
        return guess, 9999.0


def run():
    out = []
    centers = []
    for trial_mass in [0.0, 0.5, 1.0]:
        guess = np.zeros(4)
        for b in np.arange(0, 10.01, 0.25):
            mass = np.array([b, trial_mass])
            sol, err = solve(guess, mass)
            if err > 0.0001:
                print("failed", trial_mass, b, err, flush=True)
                out.append(
                    dict.fromkeys(list(out[0]), "")
                    | dict(trial_mass=trial_mass, b_mass=b, err=err)
                )
                continue
            guess = sol
            trend, delays, nearest = orbit(sol, mass)
            _, fine, _ = orbit(sol, mass, 0.03)
            diff = max(max(abs(a - b)) for a, b in zip(delays, fine))
            info = dict(
                trial_mass=trial_mass,
                b_mass=b,
                err=err,
                step_delta=diff,
                nearest=nearest,
                startb=sol[0],
                startx=sol[1],
                dpb=sol[2],
                dpx=sol[3],
            )
            for j, label in enumerate(["b", "trial"]):
                v = delays[j]
                info[label + "_rms"] = np.sqrt(np.mean(v**2))
                info[label + "_max"] = abs(v).max()
                use = []
                for n, t, change in zip(cycles[j], wanted[j], v):
                    if n in observed[j]:
                        use.append(change)
                    centers.append(
                        dict(
                            trial_mass=trial_mass,
                            b_mass=b,
                            name=label,
                            cycle=n,
                            linear=t,
                            delay=change,
                            pred=t + change / 1440,
                            measured=int(n in observed[j]),
                        )
                    )
                info[label + "_sample"] = np.sqrt(np.mean(np.array(use) ** 2))
            out.append(info)
            if b % 1 == 0:
                print(
                    trial_mass,
                    b,
                    round(info["b_sample"], 2),
                    round(info["trial_sample"], 2),
                    round(nearest, 4),
                    round(diff, 4),
                    flush=True,
                )
    write("k196timing.csv", out)
    write("k196centers_model.csv", centers)


if __name__ == "__main__":
    run()
