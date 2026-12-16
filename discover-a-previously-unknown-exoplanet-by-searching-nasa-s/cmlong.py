"""Audit the CM Dra 2019 and 2020 observations left outside the 26-window fit."""

from cmshape import np, source, write, losses, statekeys, array, loss
from cmwindow import series, pb, ep, e, p
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation as mad
import warnings

# Uniform blocks in hours around the original barycentric trial time.
blocks = [
    (15, -21, -8, -1),
    (15, -21, 1, 9),
    (24, -13, 3.4, 11.7),
    (25, -12, 3.4, 11.7),
    (26, -11, -13, -1.5),
    (26, -11, 2.5, 11.7),
]


def reference(t, y, u, k):
    # Estimate the source brightness at the same binary phase on adjacent
    # orbits. Nearest time within 0.55 native samples. Smooth in phase.
    r = np.arange(-k, k + 1)
    r = r[r != 0]
    target = u[:, None] + r[None, :] * pb
    j = np.searchsorted(t, target).clip(1, len(t) - 1)
    j -= np.asarray(abs(t[j - 1] - target) < abs(t[j] - target), int)
    val = np.where(
        (abs(t[j] - target) < 0.55 * np.median(np.diff(t)))[:, :, None], y[j], np.nan
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        phase = np.nanmedian(val, axis=1)
    finite = np.isfinite(phase).all(1)
    if not finite.any():
        return
    for i in [0, 1]:
        phase[:, i] = np.interp(u, u[finite], phase[finite, i])
    # Median over a 34-minute window, staying within the extracted block.
    return np.array([np.median(phase[abs(u - v) < 17 / 1440], axis=0) for v in u])


def profile(t, exp, row):
    cells = 25 if exp > 10 else 3
    v = t[:, None] + (np.arange(cells) + 0.5 - cells * 0.5) * exp / (cells * 1440)
    f = losses(v.ravel(), array(row, statekeys), float(row["earth"])).sum(0)
    return f.reshape(v.shape).mean(1)


def assess(x, y, m, sig, order):
    a = np.vander(x / 6, order + 1, increasing=True)

    def opt(mat, z):
        return least_squares(
            lambda q: (z - mat @ q) / sig,
            np.zeros(mat.shape[1]),
            loss="soft_l1",
            f_scale=1.8,
        )

    q = opt(a, y)
    pred = opt(a, y + m)
    amp = opt(np.column_stack([a, -m]), y)
    detrend = y - a @ amp.x[:-1]
    return dict(
        gain=2 * (q.cost - pred.cost),
        factor=amp.x[-1],
        opt_gain=2 * (q.cost - amp.cost),
        n=len(x),
        rms=sig,
        ref=sum(m < 50),
        above=sum(m > 800),
    ), detrend


def run():
    out = []
    points = []
    models = [q for q in source("cmshape.csv") if q["key"] == "sap"]
    for sec, n, l, r in blocks:
        t, y, exp = series(sec)
        c = e + n * p
        sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
        x = (t - c) * 24
        take = (x >= l) & (x <= r) & (sep > 0.047 + exp / 2880)
        u = t[take]
        hr = x[take]
        sig = mad(np.diff(y[sep > 0.064], axis=0), scale="normal", axis=0) / np.sqrt(2)
        if sec == 15:
            # Baseline noise from all adjacent out-of-eclipse half-hour pairs.
            good = (sep[:-1] > 0.07) & (sep[1:] > 0.07) & (np.diff(t) < 0.03)
            sig = mad(np.diff(y, axis=0)[good], scale="normal", axis=0) / np.sqrt(2)
        refs = {
            width: reference(t, y, u, width) if width else np.zeros_like(y[take])
            for width in [0, 3, 6, 12]
        }
        for row in models:
            m = profile(u, exp, row)
            for k, z in refs.items():
                if z is None:
                    continue
                for j, key in enumerate(["pdc", "sap"]):
                    raw = y[take, j] - z[:, j]
                    for order in [1] if sec == 15 else [1, 2]:
                        result, flux = assess(
                            hr, raw - np.median(raw), m, sig[j], order
                        )
                        out.append(
                            dict(
                                sector=sec,
                                cycle=n,
                                block=l,
                                key=key,
                                way=row["way"],
                                reference=k,
                                order=order,
                                **result,
                            )
                        )
                        if key == "sap" and k == 6 and order == 1:
                            print(
                                sec,
                                l,
                                row["way"],
                                len(m),
                                result["above"],
                                round(result["factor"], 3),
                                round(result["gain"], 1),
                                flush=True,
                            )
                            for i in range(len(m)):
                                points.append(
                                    dict(
                                        sector=sec,
                                        block=l,
                                        way=row["way"],
                                        hour=hr[i],
                                        time=u[i],
                                        raw=y[take, j][i],
                                        phase=z[i, j],
                                        flux=flux[i],
                                        model=-m[i],
                                    )
                                )
    write("cmlong.csv", out)
    write("cmlong_points.csv", points)


if __name__ == "__main__":
    run()
