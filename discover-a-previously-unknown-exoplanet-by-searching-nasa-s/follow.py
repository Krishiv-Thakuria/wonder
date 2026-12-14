"""Candidate timing, morphology and held-out-sector audit. Times BTJD and depths ppm."""

import numpy as np
from measure import load, write, events
from scipy.optimize import least_squares
from scipy.stats import binned_statistic
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

P0 = 9.989752281917676
T0 = 4187.952096232565
P = 9.99494
T = 4187.919


def chunks(a, p, t0, col=2, half=0.44, deg=2):
    t = a[:, 0]
    idx = np.rint((t - t0) / p).astype(int)
    out = []
    for n in np.unique(idx):
        time = t0 + p * n
        idx0 = np.where(abs(t - time) < half)[0]
        x = t[idx0] - time
        y = a[idx0, col]
        mask = abs(x) > 0.135
        if min(sum(x < -0.135), sum(x > 0.135), sum(abs(x) < 0.075)) < 18:
            continue
        for _ in range(3):
            trend = np.polyval(np.polyfit(x[mask], y[mask], deg), x)
            z = y - trend
            err = 1.4826 * np.median(abs(z[mask]))
            mask = (abs(x) > 0.135) & (abs(z) < 4 * err)
        m = abs(z) < max(1300, 5 * err)
        out.append(
            np.column_stack((x[m], z[m], z[m] * 0 + err, z[m] * 0 + n, a[idx0[m], 1]))
        )
    return np.vstack(out)


def shape(x, d, frac):
    return np.clip((0.5 * d - abs(x)) / (frac * d), 0, 1)


def fit(q, p=P, t0=T):
    x, y, e, n, _ = q.T

    def cost(v):
        dt, dp, d, frac, amp = v
        return (y + amp * shape(x - dt - n * dp, d, frac)) / e

    f = least_squares(
        cost,
        [0.0, 0.0, 0.17, 0.14, 280.0],
        bounds=([-0.07, -0.0004, 0.045, 0.03, 0], [0.07, 0.0004, 0.26, 0.499, 1200]),
        loss="soft_l1",
        f_scale=2,
        x_scale="jac",
    )
    dt, dp, d, frac, amp = f.x
    print(
        "BTJD, P, T14(h), ingress fraction, depth", t0 + dt, p + dp, d * 24, frac, amp
    )
    return t0 + dt, p + dp, d, frac, amp


def amplitudes(q, d, frac):
    out = []
    for n in np.unique(q[:, 3]):
        x, y, e, _, s = q[q[:, 3] == n].T
        z = shape(x, d, frac)
        amp = -z @ y / (z @ z)
        out.append(
            dict(
                cycle=int(n),
                sector=int(s[0]),
                ppm=amp,
                white_error=e[0] / np.linalg.norm(z),
            )
        )
    return out


def summary(group, a):
    if len(a) > 1:
        print(
            group,
            len(a),
            round(np.mean(a), 2),
            round(np.std(a, ddof=1) / np.sqrt(len(a)), 2),
        )


def plot(a, t0, p, d, frac, amp, filename="fold.png"):
    fig, axs = plt.subplots(
        2, 2, figsize=(11, 7), sharex=True, sharey=True, facecolor="#fcfaf4"
    )
    for ax, (label, rows, col) in zip(
        axs.flat,
        [
            ("2018 + 2020   /   corrected", a[a[:, 1] < 100], 2),
            ("2026   /   corrected", a[a[:, 1] > 100], 2),
            ("All years   /   aperture flux", a, 3),
            ("Half an orbit later   /   corrected", a, 2),
        ],
    ):
        half = label.startswith("Half")
        x, y, e, _, _ = chunks(rows, p, t0 + p / 2 * half, col).T
        bins = np.arange(-7.25, 7.26, 0.5)
        yb = binned_statistic(x * 24, y, "mean", bins=bins)[0]
        err = binned_statistic(x * 24, y, "std", bins=bins)[0] / np.sqrt(
            np.histogram(x * 24, bins)[0]
        )
        ax.axhline(0, color="#bcc9c9", lw=0.8)
        ax.errorbar(bins[1:] - 0.25, yb, yerr=err, fmt="o", ms=4, color="#095968", lw=1)
        xx = np.linspace(-7, 7, 500)
        if not half:
            ax.plot(xx, -amp * shape(xx / 24, d, frac), color="#cb6334", lw=2)
        ax.set_title(label, loc="left", size=12)
        ax.set(xlim=(-7, 7), ylim=(-610, 320))
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_facecolor("#fcfaf4")
    for ax in axs[:, 0]:
        ax.set_ylabel("Relative flux (ppm)")
    for ax in axs[-1]:
        ax.set_xlabel("Hours from trial midpoint")
    fig.suptitle(
        f"TIC 146282666    /    {p:.6f} days    /    exploratory joint fit", fontsize=18
    )
    fig.tight_layout(rect=[0.02, 0.045, 0.99, 0.96])
    fig.text(
        0.06,
        0.02,
        "NASA TESS  •  30-minute bins, nominal errors  •  Same exposures in both flux reductions  •  Host attribution unverified",
        fontsize=10,
    )
    fig.savefig(filename, dpi=155)


if __name__ == "__main__":
    a = load("146282666")
    old = a[a[:, 1] < 100]
    summary(
        "Original extrapolation before timing revision",
        events(old, P0, T0, 3.77142857 / 24)[:, 2],
    )
    t0, p, d, frac, amp = fit(chunks(a, P, T))
    for col in [2, 3]:
        q = chunks(a, p, t0, col)
        rs = amplitudes(q, d, frac)
        write("events%d.csv" % col, rs)
        for label, subset in [
            ("all", rs),
            ("old", [r for r in rs if r["sector"] < 100]),
            ("recent", [r for r in rs if r["sector"] >= 100]),
            ("odd", [r for r in rs if r["cycle"] % 2]),
            ("even", [r for r in rs if not r["cycle"] % 2]),
        ]:
            summary(label, [r["ppm"] for r in subset])
        summary(
            "half phase",
            [r["ppm"] for r in amplitudes(chunks(a, p, t0 + p / 2, col), d, frac)],
        )
    plot(a, t0, p, d, frac, amp)
