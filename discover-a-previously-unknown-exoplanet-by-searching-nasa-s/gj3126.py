"""Single-night sensitivity and period uncertainty for GJ 3126."""

from carm_test import models, fetch, nights, trig, fit, np, data
from scipy.optimize import least_squares

k, p, start, coef = next(m for m in models() if m[0] == "J02015+637")
d = fetch("GJ3126")


def diagnostics(a, period=p, c=coef):
    t, y, s = a.T
    signal = trig(t - start, 1 / period) @ c
    X = np.column_stack((t - t.mean(), np.ones(len(y))))
    err = np.hypot(s, 2)
    z = y - X @ fit(X, y, err)
    h = signal - X @ fit(X, signal, err)
    return np.corrcoef(z, h)[0, 1], 1 - np.sum((z - h) ** 2) / np.sum(z**2)


for ins in sorted(set(d["instrument_name"])):
    a = nights(d, ins)
    if len(a) < 5:
        continue
    print(ins, len(a), a[:, 0].min(), a[:, 0].max(), np.round(diagnostics(a), 3))
    omitted = np.array([diagnostics(np.delete(a, i, axis=0)) for i in range(len(a))])
    print(
        "delete one night ranges, corr and gain",
        omitted.min(0).round(3),
        omitted.max(0).round(3),
    )
    shifts = np.array(
        [
            diagnostics(a, p, trig(np.array([x, x + 0.25]), 1) @ coef)
            for x in np.arange(1000) / 1000
        ]
    )
    print(
        "fraction of alternate phases doing at least as well",
        np.mean(shifts >= diagnostics(a), 0),
    )
    for delta in [-1, -0.5, 0, 0.5, 1]:
        print("period offset", delta, np.round(diagnostics(a, p + delta), 3))
obs = dict(data())[k]
t, y, s = obs[:, :3].T
t = t - t[0]
s = np.hypot(s, np.median(s[:36]))
periods = [24.489620414, 105.279947936]


def design(t, p):
    return np.column_stack((np.ones(len(t)), t / 365, *[trig(t, 1 / z) for z in p]))


def run(ix):
    def r(p):
        X = design(t[ix], p)
        return (X @ fit(X, y[ix], s[ix]) - y[ix]) / s[ix]

    sol = least_squares(r, periods, bounds=([24, 98], [25, 113]))
    return sol.x, np.sqrt(
        np.diag(np.linalg.inv(sol.jac.T @ sol.jac)) * np.mean(sol.fun**2)
    )


for n in [36, len(t)]:
    print("n,periods,local errors", n, *run(np.arange(n)))
    shifts = np.array([run(np.delete(np.arange(n), i))[0] for i in range(n)])
    print("delete one night period ranges", shifts.min(0), shifts.max(0))
