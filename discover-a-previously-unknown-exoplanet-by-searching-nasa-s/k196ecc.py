"""Perturb both Kepler-196 eccentricity vectors and test the implied timing patterns."""

from k196timing import (
    np,
    root,
    periods,
    epochs,
    pivot,
    star,
    integrated,
    cycles,
    source,
    write,
)
from k196compare import windows, measure
from scipy.stats import qmc


def eccentric(params, mass, q, step=0.06):
    epoch = epochs + params[:2] / 24
    period = periods + params[2:] / 1440
    if max(abs(params[2:])) > 500 or max(abs(params[:2])) > 48:
        raise ValueError
    omega = 2 * np.pi / period
    radius = ((1 + mass / star) / omega**2) ** (1 / 3)
    ecc = q[:2]
    arg = q[2:]
    g = np.sqrt(1 - ecc**2)
    E0 = np.arctan2(-g * np.sin(arg), ecc + np.cos(arg))
    M = E0 - ecc * np.sin(E0) + (pivot - epoch) * omega
    E = M
    for _ in range(6):
        E = E - (E - ecc * np.sin(E) - M) / (1 - ecc * np.cos(E))

    def rotate(x, y):
        return np.column_stack(
            [x * np.sin(arg) + y * np.cos(arg), x * np.cos(arg) - y * np.sin(arg)]
        )

    pos = rotate(radius * (np.cos(E) - ecc), radius * g * np.sin(E))
    v = radius * omega / (1 - ecc * np.cos(E))
    vel = rotate(-v * np.sin(E), v * g * np.cos(E))
    state = np.r_[pos.ravel(), vel.ravel()]
    return integrated(mass, state, radius, step)


def solve(guess, mass, q):
    try:

        def f(params):
            return eccentric(params, mass, q)[0]

        r = root(
            f, guess, method="hybr", options=dict(xtol=1e-7, eps=1.0e-9, maxfev=40)
        )
        trend, dt, near = eccentric(r.x, mass, q)
        if max(abs(trend)) > 1e-4:
            return
        return r.x, dt, near
    except (AssertionError, ValueError):
        return


def run():
    photometry = list(windows())
    base = source("k196timing.csv")
    seed = qmc.Sobol(4, scramble=True, seed=196).random_base2(10)
    qset = np.vstack((np.zeros(4), seed * np.array([0.03, 0.03, 2 * np.pi, 2 * np.pi])))
    out = []
    report = []
    for bmass in [3.0, 5.0]:
        mass = np.array([bmass, 0.5])
        start = next(
            r
            for r in base
            if float(r["trial_mass"]) == 0.5 and float(r["b_mass"]) == bmass
        )
        guess = np.array([float(start[k]) for k in ["startb", "startx", "dpb", "dpx"]])
        good = []
        times = []
        for i, q in enumerate(qset):
            if i % 100 == 0:
                print(bmass, i, len(good), flush=True)
            info = dict(b_mass=bmass, index=i, eb=q[0], ex=q[1], argb=q[2], argx=q[3])
            sol = solve(guess, mass, q)
            if sol is None:
                out.append(dict(**info, status="fit"))
                continue
            params, dt, near = sol
            info.update(
                dict(
                    startb=params[0],
                    startx=params[1],
                    dpb=params[2],
                    dpx=params[3],
                    nearest=near,
                    brms=np.sqrt(np.mean(dt[0] ** 2)),
                    xrms=np.sqrt(np.mean(dt[1] ** 2)),
                )
            )
            if max(abs(v).max() for v in dt) > 375:
                out.append(dict(**info, status="window"))
                continue
            try:
                fine = eccentric(params, mass, q, 0.03)[1]
                err = max(abs(z - y).max() for z, y in zip(fine, dt))
            except (AssertionError, ValueError):
                err = 999.0
            info["step_delta"] = err
            if err > 0.1:
                out.append(dict(**info, status="step"))
                continue
            info["status"] = "ok"
            out.append(info)
            good.append(info)
            times.append(dt)
        offsets = {
            (label, n): np.array([t[k][i] for t in times])
            for k, label in enumerate(["b", "trial"])
            for i, n in enumerate(cycles[k])
        }
        offsets = {key: np.r_[0.0, val] for key, val in offsets.items()}
        stats = {}
        for (order, key, label, phase), num, den in measure(photometry, offsets):
            tag = order, key, label
            if tag not in stats:
                stats[tag] = [np.zeros(len(num)), np.zeros(len(den))]
            stats[tag][0] += num
            stats[tag][1] += den
        for (order, key, label), (num, den) in stats.items():
            h = num / np.sqrt(den)
            for r, v in zip(good, h[1:]):
                report.append(
                    dict(
                        b_mass=bmass,
                        index=r["index"],
                        order=order,
                        key=key,
                        name=label,
                        score=v,
                        change=v * v - h[0] ** 2,
                    )
                )
        fields = list(good[0])
        write("k196ecc.csv", [{k: r.get(k, "") for k in fields} for r in out])
        write("k196eccscore.csv", report)
        print("complete", bmass, len(good), flush=True)


if __name__ == "__main__":
    run()
