"""Plot the fixed set of TOI-6257 windows using only the two-minute timing fit."""

from fit6257 import p, e, np, segments, csv, write
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator


def profile(a, group, model):
    mid, period, h = [float(model[k]) for k in ("epoch", "period", "duration_hours")]
    result = []
    for c, col in enumerate(["corr", "raw"]):
        floor = 0.6 * np.median([s[-1][c] for s in a])
        for t in np.arange(-8, 8.1, 0.5):
            y = []
            w = []
            for sec, n, x, Q, resid, dt, sigma in a:
                u = x - 24 * ((mid - e) + (period - p) * n)
                m = abs(u - t) < 0.25
                if not m.any():
                    continue
                y.append(resid[m, c].mean())
                w.append(1 / max(sigma[c], floor) ** 2)
            y, w = np.array(y), np.array(w)
            if len(y) < 3:
                continue
            w /= w.sum()
            avg = y @ w
            err = np.sqrt(np.sum(((y - avg) * w) ** 2) * len(y) / (len(y) - 1))
            result.append(
                dict(
                    group=group, col=col, hours=t, flux_ppm=avg, err=err, events=len(y)
                )
            )
    return result


def draw():
    rows = list(csv.DictReader(open("fits6257.csv")))
    model = next(
        r for r in rows if r["group"] == r["model"] == "spoc" and r["col"] == "0"
    )
    h = float(model["duration_hours"])
    fig, axs = plt.subplots(2, 1, figsize=(10.7, 7.7), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.108, right=0.97, bottom=0.16, top=0.81, hspace=0.39)
    navy = "#122943"
    teal = "#087674"
    gold = "#b04c20"
    data = []
    for ax, g, caption, color in zip(
        axs,
        ["spoc", "qlp"],
        [
            "Two-minute observations   ·   19 windows",
            "Separate full-frame dates   ·   20 windows",
        ],
        [teal, gold],
    ):
        sub = profile(segments(g), g, model)
        data.extend(sub)
        v = np.array(
            [
                [r[k] for k in ["hours", "flux_ppm", "err"]]
                for r in sub
                if r["col"] == "corr"
            ]
        )
        ax.spines[:].set_visible(False)
        ax.set_facecolor("#f7f9fa")
        ax.axvspan(-h / 2, h / 2, color="#dce5ee", alpha=0.78, lw=0)
        ax.set_xlim(-8.4, 8.4)
        ax.axhline(0, color="#abb5bf", lw=1)
        ax.tick_params(labelcolor=navy, length=0, pad=6)
        ax.xaxis.set_major_locator(MultipleLocator(2))
        ax.yaxis.set_major_locator(MultipleLocator(200))
        ax.set_title(
            caption, color=navy, loc="left", fontsize=13, fontweight="bold", pad=9
        )
        ax.errorbar(
            v[:, 0],
            v[:, 1],
            yerr=v[:, 2],
            color=color,
            ecolor=color + "8a",
            elinewidth=1.2,
            fmt="o",
            markersize=4.8,
        )
        ax.set_ylabel("Flux change (ppm)", fontsize=11, color=navy)
    axs[1].set_xlabel(
        "Hours from the center predicted by the two-minute fit", labelpad=8, color=navy
    )
    fig.text(
        0.055,
        0.929,
        "TOI-6257   /   A possible third transit signal",
        fontsize=21,
        color=navy,
        fontweight="bold",
    )
    fig.text(
        0.055,
        0.875,
        "Same 11.66755-day clock in both panels. Shading marks the fitted transit window.",
        fontsize=12,
        color=navy,
    )
    fig.text(
        0.055,
        0.033,
        "TESS   •   Corrected flux in 30-minute bins, weighted by sector noise. Bars show scatter errors across events.",
        fontsize=10,
        color=navy,
    )
    fig.savefig("toi6257.png", dpi=165)
    write("profile6257.csv", data)


if __name__ == "__main__":
    draw()
