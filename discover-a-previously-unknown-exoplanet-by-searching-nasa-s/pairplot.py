"""Show alternating cycles and the bidirectional prediction test."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from beatlist import read


def plot():
    rows = read("pairstack.csv")
    results = read("paircompare.csv")
    fig = plt.figure(figsize=(11.6, 8.25))
    navy = "#153548"
    blue = "#027f86"
    orange = "#cc5429"
    ink = "#294458"
    fig.text(
        0.084,
        0.941,
        "Could a faint pair of stars explain TOI-6257’s dips?",
        weight="bold",
        fontsize=20,
        color=navy,
    )
    fig.text(
        0.085,
        0.896,
        "An 11.67-day transit repeats the same shape. A 23.34-day binary can alternate between two eclipses.",
        fontsize=11.8,
        color=ink,
    )
    grid = fig.add_gridspec(
        2,
        2,
        left=0.088,
        right=0.969,
        bottom=0.327,
        top=0.797,
        hspace=0.415,
        wspace=0.11,
    )
    markers = [
        Line2D(
            [], [], ls="", marker="o", ms=5, color=navy, label="TESS in 30-minute bins"
        ),
        Line2D([], [], lw=2.4, color=blue, label="Planet on bright star"),
        Line2D([], [], lw=2.3, ls="--", color=orange, label="Two stars at neighbor"),
    ]
    fig.legend(
        handles=markers,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.891),
        ncol=3,
        frameon=False,
        fontsize=10.3,
    )
    for c in (0, 1):
        for i in (0, 1):
            ax = fig.add_subplot(grid[c, i])
            sub = [r for r in rows if int(r["col"]) == c and int(r["parity"]) == i]
            t, y, se, a, b = np.array(
                [[r[k] for k in ("hour", "y", "se", "planet", "binary")] for r in sub],
                float,
            ).T
            ax.axhline(0, lw=0.6, color="#90a9b4", zorder=0)
            ax.errorbar(
                t,
                y,
                se,
                fmt="o",
                color=navy,
                ms=3.7,
                elinewidth=1.35,
                ecolor="#9aafb9",
                zorder=2,
            )
            ax.plot(t, a, color=blue, lw=2.65, zorder=3)
            ax.plot(t, b, color=orange, lw=2.2, ls="--", zorder=4)
            ax.set(
                xlim=(-6.34, 6.34),
                xticks=range(-6, 7, 2),
                ylim=(-545, 618),
                yticks=[-400, -200, 0, 200, 400],
            )
            if i:
                ax.tick_params(labelleft=False)
            ax.set_title(
                ("Odd" if i else "Even")
                + " cycles   /   "
                + ("raw" if c else "corrected")
                + " flux",
                loc="left",
                fontsize=11.6,
                pad=4,
                color=navy,
                weight="bold",
            )
            ax.tick_params(length=0, labelsize=9, colors=ink)
            ax.grid(axis="y", color="#d9e2e6", lw=0.6, zorder=0)
            ax.spines[:].set_visible(False)
    fig.text(
        0.016,
        0.567,
        "Relative flux (ppm)",
        rotation=90,
        va="center",
        fontsize=11,
        color=ink,
    )
    fig.text(
        0.523,
        0.275,
        "Hours from fitted transit center",
        ha="center",
        fontsize=11,
        color=ink,
    )
    fig.text(
        0.085,
        0.213,
        "Which model better predicts the other dates?",
        fontsize=13.5,
        weight="bold",
        color=navy,
    )
    ax = fig.add_axes([0.29, 0.069, 0.676, 0.099])
    ax.axvline(0, lw=1.1, color=ink)
    for c, y in enumerate([1, 0]):
        r = next(r for r in results if r["train"] == "both" and int(r["col"]) == c)
        mu, l, h = [float(r[k]) for k in ("delta", "lo", "hi")]
        ax.plot([l, h], [y, y], lw=3, color="#7994a4", solid_capstyle="round")
        ax.plot(mu, y, "o", color=blue, ms=8)
        ax.text(
            -13,
            y,
            ("Raw" if c else "Corrected"),
            va="center",
            ha="right",
            color=ink,
            fontsize=10.5,
        )
    ax.set(ylim=(-0.45, 1.45), xlim=(-10, 30), yticks=[], xticks=[-10, 0, 10, 20, 30])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=ink, labelsize=9)
    fig.text(
        0.088,
        0.012,
        "Negative favors the binary. Positive favors the planet. Bars show the central 95% of sector resamples of the score difference.",
        fontsize=9.4,
        color=ink,
    )
    fig.savefig("pair6257.png", dpi=142)


if __name__ == "__main__":
    plot()
