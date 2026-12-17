"""Recover a binary clock from unordered pairs of little transits."""

from cminputs import read, write, period, epoch, np
from scipy.optimize import least_squares, brentq
from io import BytesIO
import subprocess, sys

circular = "--circular" in sys.argv
name = "cminvcirc" if circular else "cminverse"

center = epoch + 20 * period


def points(key, original):
    table = read("cmtimes.csv" if original else "cminputs.csv")
    rows = sorted(
        [r for r in table if r["key"] == key and int(r["sector"]) != 56],
        key=lambda r: float(r["obs"]),
    )
    assert len(rows) == 26
    t = np.array([float(r["obs"]) for r in rows])
    n = np.array([int(r["cycle"]) for r in rows])
    sec = np.array([int(r["sector"]) for r in rows])
    assert (sec[::2] == sec[1::2]).all()
    return t, n, sec


def initial(t, n):
    y = 1440 * (t - epoch - period * n)
    buf = BytesIO()
    np.savetxt(buf, np.column_stack([t - center, n, y]))
    proc = subprocess.run(
        ["./cminverse"] + (["circular"] if circular else []),
        input=buf.getvalue(),
        capture_output=True,
        check=True,
    )
    arr = np.loadtxt(BytesIO(proc.stdout))
    z = arr[:, 1]
    idx = np.flatnonzero((z <= np.r_[z[1:], np.inf]) & (z <= np.r_[np.inf, z[:-1]]))
    order = idx[np.argsort(z[idx])]
    return arr, order


def signed(a, t):
    f, ph = a[:2]
    v = np.sin(2 * np.pi * ((t - center) * f + ph))
    w = v.reshape(-1, 2)
    order = np.where(w.sum(1) >= 0, 1, -1)
    return v * np.column_stack([-order, order]).ravel()


def residual(a, t, n):
    f, ph, b, g, d = a
    return (t - epoch - n * period) * 1440 - b - g * n - d * signed(a, t)


def refine(q, t, n):
    f, l, ph, b, g, d = q
    a = np.array([f, ph, b, g, d])
    df = 0.16 / np.ptp(t)
    bounds = (
        [max(1 / 6, f - df), ph - 0.19, -np.inf, -np.inf, 0],
        [min(2.5, f + df), ph + 0.19, np.inf, np.inf, np.inf],
    )

    def model(x):
        if circular:
            return np.r_[x, 1440 * np.cbrt(period / x[0] ** 2) / (4 * np.pi)]
        return x

    scale = [1e-5, 0.01, 10, 0.3, 20]
    if circular:
        a = a[:4]
        bounds = [r[:4] for r in bounds]
        scale = scale[:4]
    opt = least_squares(
        lambda x, t, n: residual(model(x), t, n),
        a,
        args=(t, n),
        x_scale=scale,
        loss="soft_l1",
        f_scale=15,
        bounds=bounds,
    )
    return model(opt.x), opt.cost / 225


def forecast(a):
    # Every crossing of each sinusoid. Extra roots are kept.
    n = round((2849.4 - epoch) / period)
    f, ph, b, g, d = a
    mid = epoch + n * period + (b + g * n) / 1440
    roots = []
    for sign in [-1, 1]:

        def fun(u):
            return u - sign * d * np.sin(
                2 * np.pi * ((mid - center + u / 1440) * f + ph)
            )

        grid = np.linspace(-d - 1, d + 1, 2401)
        h = fun(grid)
        for j in np.flatnonzero(h[:-1] * h[1:] <= 0):
            roots.append(mid + brentq(fun, grid[j], grid[j + 1]) / 1440)
    return sorted(roots)


def one(key, original):
    t, n, sec = points(key, original)
    arr, order = initial(t, n)
    print(key, original, len(arr), len(order), flush=True)
    trials = [refine(arr[j], t, n) for j in order[:160]]
    trials.sort(key=lambda x: x[1])
    out = []
    details = []
    for a, loss in trials:
        f, ph, b, g, d = a
        if any(abs(f - r["f"]) < 0.20 / np.ptp(t) for r in out):
            continue
        residuals = residual(a, t, n)
        reserve = forecast(a)
        row = dict(
            key=key,
            original=int(original),
            rank=len(out) + 1,
            loss=loss,
            f=f,
            period=1 / f,
            phase=ph % 0.5,
            epoch=epoch + b / 1440,
            recurrence=period + g / 1440,
            amplitude=d,
            mae=np.median(abs(residuals)),
            rms=np.sqrt(np.mean(residuals**2)),
            roots56=len(reserve),
            first56=reserve[0],
            last56=reserve[-1],
        )
        out.append(row)
        if len(out) <= 3:
            for i in range(len(t)):
                details.append(
                    dict(
                        key=key,
                        original=int(original),
                        rank=len(out),
                        sector=sec[i],
                        cycle=n[i],
                        obs=t[i],
                        offset=(t[i] - row["epoch"] - n[i] * row["recurrence"]) * 1440,
                        projected=d * signed(a, t)[i],
                        residual=residuals[i],
                    )
                )
    print([(round(r["period"], 7), round(r["loss"], 2)) for r in out[:6]], flush=True)
    return out, details


def run():
    results = []
    table = []
    for old in [False, True]:
        for key in ["sap", "pdc"]:
            out, detail = one(key, old)
            results.extend(out)
            table.extend(detail)
            write(name + ".csv", results)
            write(name + "dips.csv", table)


if __name__ == "__main__":
    run()
