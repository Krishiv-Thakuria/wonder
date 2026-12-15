"""Measured light in the two neighbor tests, the comparison star and a flagged visit."""

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from beatlist import read
from dr4ccd import np
from dr4times import periods


def plot():
    v = read("dr4result.csv")
    raw = read("dr4ccdraw.csv")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": "#becbd2",
            "text.color": "#173449",
            "xtick.color": "#33505d",
            "ytick.color": "#33505d",
            "axes.labelcolor": "#33505d",
        }
    )
    teal, orange, soft, blue = "#00746b", "#b84319", "#bad1d4", "#136ba7"
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.1))
    fig.subplots_adjust(
        left=0.085, right=0.977, bottom=0.15, top=0.815, wspace=0.23, hspace=0.68
    )
    fig.text(0.04, 0.94, "Did the neighboring stars fade?", fontsize=22, weight="bold")
    fig.text(
        0.04,
        0.89,
        "Gaia DR4   /   Each point is one visit in visible light. The shaded band marks the predicted crossing.",
        fontsize=12,
    )
    for j, (k, label, lim, title) in enumerate(
        [
            (
                "control",
                "Eclipsing control",
                (-4, 4),
                "The six faintest visits all fall inside the window",
            ),
            (
                "1438f",
                "TOI-1438   /   faint neighbor",
                (-7, 7),
                "Both central visits are far above a 79% eclipse",
            ),
            (
                "6257f",
                "TOI-6257   /   faint neighbor",
                (-17, 17),
                "One visit falls inside the proposed planet transit",
            ),
        ]
    ):
        ax = axes.ravel()[j]
        z = [r for r in v if r["star"] == k]
        x, y, err, inside = [
            np.array([float(r[c]) for r in z])
            for c in ("dt", "g_depth", "g_error", "inside")
        ]
        d = periods[k[:4]][2]
        ax.axvspan(-d / 2, d / 2, color="#daf1ec")
        ax.axhline(100, lw=1, color="#718790", ls=":")
        for mask, color in [(inside == 0, soft), (inside > 0, teal)]:
            ax.errorbar(
                x[mask],
                100 - y[mask],
                yerr=err[mask],
                color=color,
                fmt="o",
                capsize=2,
                lw=1,
                ms=5,
            )
        if j == 1:
            ax.plot([-d / 2, d / 2], [21, 21], color=orange, lw=2)
            ax.text(
                1.4,
                21,
                "Expected if this star lost 79%",
                va="center",
                color=orange,
                fontsize=9,
            )
        if j == 2:
            ax.scatter(
                [6.484], [86.736], marker="x", color=orange, s=64, lw=2, zorder=4
            )
            ax.text(
                8.0, 86.0, "Binary forecast", ha="left", color=orange, fontsize=9
            )
        ax.set(
            xlim=lim,
            ylim=[(58, 113), (10, 135), (80, 132)][j],
            xlabel="Hours from predicted midpoint",
            ylabel="Relative flux",
        )
        ax.yaxis.set_major_formatter(PercentFormatter(100, 0))
        ax.text(0, 1.18, label, transform=ax.transAxes, fontsize=13, weight="bold")
        ax.text(0, 1.055, title, transform=ax.transAxes, fontsize=10)
    ax = axes[1, 1]
    z = [r for r in v if r["star"] == "6257b"]
    bad = {
        r["transit_id"]
        for r in z
        if int(r["inside"]) or float(r["model0"]) > 0 or float(r["model1"]) > 0
    }
    tid = next(r["transit_id"] for r in z if int(r["inside"]))
    for i in range(1, 10):
        a = [r for r in raw if r["star"] == "6257b" and int(r["af"]) == i]
        m = np.nanmedian(
            [
                float(r["flux"])
                for r in a
                if r["transit_id"] not in bad and float(r["flux"]) > 0
            ]
        )
        r = next(r for r in a if r["transit_id"] == tid)
        flag = int(r["phot"]) & 128
        ax.errorbar(
            i,
            100 * float(r["flux"]) / m,
            yerr=100 * float(r["error"]) / m,
            fmt="o",
            capsize=3,
            color=orange if flag else blue,
        )
    ax.axhline(99.9785, ls="--", color=teal, lw=1.25)
    ax.text(
        0,
        1.18,
        "TOI-6257   /   bright star",
        transform=ax.transAxes,
        fontsize=13,
        weight="bold",
    )
    ax.text(
        0,
        1.055,
        "Individual readings during the November 2014 visit",
        transform=ax.transAxes,
    )
    ax.text(5.65, 98.7, "Two flagged readings", fontsize=9, color=orange)
    ax.set(
        xlabel="Detector number in a single visit",
        ylabel="Relative flux",
        xticks=range(1, 10),
    )
    ax.yaxis.set_major_formatter(PercentFormatter(100, 1))
    fig.text(
        0.045,
        0.05,
        "Only visits near each midpoint are shown. Error bars use reported uncertainties. The dashed line marks the 215 ppm TESS dip.",
        fontsize=10,
    )
    fig.text(
        0.045,
        0.022,
        "The binary forecast and the proposed planet transit in the lower left panel are on different dates. Data from ESA / Gaia / DPAC.",
        fontsize=9,
    )
    fig.savefig("dr4plot.png", dpi=170)


if __name__ == "__main__":
    plot()
