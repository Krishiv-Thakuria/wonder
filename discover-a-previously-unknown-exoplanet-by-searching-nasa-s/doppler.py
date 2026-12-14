"""HD 17970 joint RV period fit including intra-instrument offsets and trend."""

from check_rv import data
from scipy.optimize import minimize_scalar
import numpy as np
import matplotlib.pyplot as plt
import csv


def fit(t, y, e, lo=71.8, hi=72.8, covars=None):
    time = t - 2456000
    X = np.column_stack([np.ones(len(t)), time / 1000, t >= 2457174])
    if covars is not None:
        X = np.column_stack([X, covars])

    def solve(p):
        phi = time * 2 * np.pi / p
        A = np.column_stack([X, np.sin(phi), np.cos(phi)])
        b = np.linalg.lstsq(A / e[:, None], y / e, rcond=None)[0]
        err = (y - A @ b) / e
        return err @ err, b, A

    f = minimize_scalar(lambda p: solve(p)[0], bounds=(lo, hi), method="bounded")
    p = f.x
    chi, b, A = solve(p)
    amp = np.linalg.norm(b[-2:])
    center = 2456000 + p * np.arctan2(b[-1], -b[-2]) / (2 * np.pi)
    return p, amp, center, A @ b, y - A[:, :-2] @ b[:-2], chi


if __name__ == "__main__":
    a = data()
    t, y, e = a[:3]
    e = np.hypot(e, 1.5)
    p, K, c, model, z, chi = fit(t, y, e)
    print(
        "period, K, inferior conjunction BJD, residual RMS", p, K, c, np.std(y - model)
    )
    print(
        "Msin(i) Earth masses", K / 0.08946 * (p / 365.25) ** (1 / 3) * 0.85 ** (2 / 3)
    )
    for i in [3, 4, 5, 6, 7, 9, 10]:
        m = np.isfinite(a[i])
        v = (a[i, m] - a[i, m].mean()) / a[i, m].std()
        print(
            "column",
            i,
            np.round(
                fit(
                    t[m],
                    y[m] if i != 3 else a[i, m],
                    e[m],
                    covars=v if i != 3 else None,
                )[:2],
                4,
            ),
        )
    rng = np.random.default_rng(17970)
    runs = []
    for j in range(1500):
        ii = rng.integers(len(t), size=len(t))
        runs.append(fit(t[ii], y[ii], e[ii])[:3])
    ps, ks, cs = np.array(runs).T
    cs += np.rint((c - cs) / ps) * ps
    print(
        "conditional percentiles",
        np.percentile(ps, [16, 50, 84]),
        np.percentile(ks, [16, 50, 84]),
    )
    with open("windows.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["cycle", "BTJD16", "BTJD50", "BTJD84"])
        for n in range(17, 77):
            q = np.percentile(cs + n * ps - 2457000, [16, 50, 84])
            w.writerow([n, *q])
            if any(abs(q[1] - s) < 50 for s in [1400, 2120, 3970, 4250]):
                print(n, q.round(3))
    fig, ax = plt.subplots(figsize=(10, 5.2), facecolor="#f7f6f1")
    phase = ((t - c) / p + 0.5) % 1 - 0.5
    ax.set_facecolor("#f7f6f1")
    for m, color, label in [
        (t < 2457174, "#076761", "Before fibre upgrade"),
        (t >= 2457174, "#ad4630", "After upgrade"),
    ]:
        ax.errorbar(
            phase[m],
            z[m],
            yerr=a[2, m],
            fmt="o",
            ms=5,
            color=color,
            alpha=0.82,
            label=label,
        )
    xx = np.linspace(-0.5, 0.5, 600)
    ax.plot(
        xx, -K * np.sin(2 * np.pi * xx), c="#122943", lw=2, label="Circular trial model"
    )
    ax.set(
        xlabel="Cycle relative to inferred conjunction",
        ylabel="Radial velocity (m/s)",
        xlim=(-0.52, 0.52),
    )
    ax.set_title(
        f"HD 17970    /    {len(t)} HARPS nights    /    {p:.3f} days",
        loc="left",
        size=18,
        pad=16,
    )
    ax.legend(ncol=3, fontsize=10, loc="upper center", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(rect=[0.01, 0.06, 0.99, 0.99])
    fig.text(
        0.087,
        0.035,
        "ESO HARPS   •   Perdelwitz et al.   •   Trend and offsets removed. Bars show internal errors only.",
        size=10,
    )
    fig.savefig("velocity.png", dpi=150)
