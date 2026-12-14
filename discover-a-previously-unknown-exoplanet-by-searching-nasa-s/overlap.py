"""Test the previously excluded window, forecasting from separated events."""

from follow import *
from scipy.optimize import minimize_scalar

ts, ps = 4187.93096, 9.99498949
tl, pl = 1398.33255, 28.896302


def project(x, y, deg):
    b = np.vander(x, deg + 1)
    return y - b @ np.linalg.lstsq(b, y, rcond=None)[0]


def parts(a, ep, p, ns, col, half):
    q = []
    for n in ns:
        x = a[:, 0] - ep - n * p
        k = abs(x) < half
        y = a[k, col]
        x = x[k]
        err = 1.048 * np.median(abs(np.diff(y)))
        k2 = abs(y - np.median(y)) < 6 * max(err, 100)
        q.append((x[k2], y[k2], err, n))
    return q


def train(q, deg, short):
    def residual(v):
        dur, frac, depth = v[:3]
        return np.concatenate(
            [
                project(
                    x,
                    y
                    + depth
                    * shape(x - (v[3] + v[4] * n if short else v[3 + i]), dur, frac),
                    deg,
                )
                / err
                for i, (x, y, err, n) in enumerate(q)
            ]
        )

    bounds = (
        [0.14, 0.03, 10] + ([-0.06, -0.0002] if short else [-0.12] * len(q)),
        [0.4, 0.45, 950] + ([0.06, 0.0002] if short else [0.12] * len(q)),
    )
    start = (
        [0.23, 0.12, 270, 0, 0]
        if short
        else [0.3, 0.1, 430, 0.06, -0.05, 0.01, 0, 0.01]
    )
    return least_squares(
        residual, start, bounds=bounds, x_scale="jac", loss="soft_l1"
    ).x


def compare(a, deg=1, col=2, half=0.55):
    sq = parts(a, ts, ps, [-280, -279, -207, -205, 0, 1, 2, 3, 4, 5, 7, 8], col, half)
    lq = parts(a, tl, pl, [0, 25, 97, 98, 99], col, half)
    s = train(sq, deg, True)
    l = train(lq, deg, False)
    x, y, err, n = parts(a, tl, pl, [100], col, half)[0]
    dt = np.polyval(np.polyfit([97, 98, 99], l[-3:], 1), 100)
    ds = ts + s[3] + 10 * (ps + s[4]) - tl - 100 * pl
    short = shape(x - ds, *s[:2])
    long = shape(x - dt, *l[:2])
    z = project(x, short, deg)
    r = project(x, y + l[2] * long, deg)
    amp = -z @ r / (z @ z)

    def cost(amp):
        b = project(x, y + l[2] * long + amp * short, deg)
        return (b @ b) / err**2

    free = np.linalg.lstsq(
        project(x, np.column_stack([-short, -long]), deg),
        project(x, y, deg),
        rcond=None,
    )[0]

    def flexible(extra):
        def profile(offset):
            w = project(x, shape(x - offset, *l[:2]), deg)
            v = project(x, y + extra * short, deg)
            depth = -w @ v / (w @ w)
            return np.sum((v + depth * w) ** 2) / err**2, offset * 1440, depth

        return min(profile(z) for z in np.linspace(-0.11, 0.11, 221))

    a0 = flexible(0)
    a1 = flexible(s[2])
    print(
        "free-center improvement, long-only offset min/depth, joint offset/depth",
        np.round([a0[0] - a1[0], *a0[1:], *a1[1:]], 1),
    )
    print(
        col,
        deg,
        half,
        "train D h/ppm",
        (s[[0, 2]] * [24, 1]).round(2),
        (l[[0, 2]] * [24, 1]).round(2),
        "centers min",
        np.round([ds * 1440, dt * 1440], 1),
        "fixed short ppm,white error,delta chi2",
        np.round([amp, err / np.linalg.norm(z), cost(0) - cost(s[2])], 1),
        "free short,long",
        free.round(1),
        flush=True,
    )
    if col == 2 and deg == 1 and half == 0.55:
        print("long offsets min", np.round(l[3:] * 1440, 1), "short fit", s)
        trend = y + l[2] * long + s[2] * short
        corrected = y - (trend - project(x, trend, deg))
        fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
        for t in np.arange(-6, 8, 0.25):
            m = abs(x * 24 - t) < 0.125
            if sum(m) > 3:
                ax.errorbar(
                    t,
                    corrected[m].mean(),
                    corrected[m].std() / np.sqrt(sum(m)),
                    fmt=".",
                    color="#294258",
                )
        ax.plot(x * 24, -l[2] * long, label="Long sequence alone", color="#dd8140")
        ax.plot(
            x * 24,
            -l[2] * long - s[2] * short,
            label="Both predictions",
            color="#0f8b86",
        )
        ax.set(
            xlim=(-6, 7),
            xlabel="Hours relative to long ephemeris",
            ylabel="Corrected brightness (ppm)",
            title="TOI-4298   /   overlapping window, common fitted baseline",
        )
        ax.legend()
        fig.savefig("overlap.png", dpi=160)


if __name__ == "__main__":
    a = load("146282666")
    for col in (2, 3):
        for deg in (1, 2):
            for half in (0.55, 0.8):
                compare(a, deg, col, half)
