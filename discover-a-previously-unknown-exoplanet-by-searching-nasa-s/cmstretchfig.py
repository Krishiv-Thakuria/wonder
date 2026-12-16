"""Show duration estimates with their sensitivity to the treatment of stellar light."""

import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path


def run():
    rows = list(csv.DictReader(Path("cmstretchparts.csv").open()))
    v = np.array([76, 78, 79, 82, 83, 84, 85])
    ink, muted = "#122737", "#526671"
    colors = ["#007e78", "#bc5437"]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.4), sharey=True)
    fig.subplots_adjust(left=0.082, right=0.964, wspace=0.098, top=0.744, bottom=0.27)
    for k, ax in enumerate(axes):

        def get(sector):
            return [
                r
                for r in rows
                if r["method"] == "flex"
                and int(r["sector"]) == sector
                and int(r["star"]) == k + 1
            ]

        data = [get(s) for s in v]
        widths = np.array([float(q[0]["predicted"]) for q in data])
        y = np.array([[float(r["peak_grid"]) for r in q] for q in data])
        color = colors[k]
        ax.set(xlim=(75.3, 85.7), ylim=(20, 76), xticks=v, yticks=np.arange(20, 71, 10))
        ax.grid(axis="y", color="#dce3e8", lw=0.8)
        ax.set_axisbelow(True)
        ax.set_facecolor("#f8fafb")
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.tick_params(length=0, labelcolor=muted, labelsize=11, pad=7)
        ax.plot(v, widths, lw=2.5, color=color, zorder=3)
        ax.scatter(
            v, widths, s=32, edgecolors=color, facecolors="white", lw=1.6, zorder=4
        )
        ax.vlines(v, y.min(1), y.max(1), lw=2.4, color="#8f9faa", zorder=5)
        ax.scatter(v, y[:, 0], c=ink, s=49, edgecolor="white", lw=1, zorder=6)
        ax.set_title(
            "Star " + str(k + 1),
            loc="left",
            color=color,
            fontsize=14,
            pad=8,
            fontweight="bold",
        )
        ax.set_xlabel("TESS sector", labelpad=9, fontsize=12, color=ink)
    axes[0].set_ylabel(
        "Duration at half depth (minutes)", fontsize=12, color=ink, labelpad=12
    )
    fig.text(
        0.081,
        0.923,
        "How long should each dip last?",
        fontsize=25,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.082,
        0.862,
        "CM Draconis    /    Seven visits in 2024    /    One orbit fitted to earlier observations",
        fontsize=14,
        color=muted,
    )
    handles = [
        Line2D(
            [],
            [],
            color=colors[k],
            lw=2.5,
            marker="o",
            mfc="white",
            label=f"Star {k + 1} prediction",
        )
        for k in [0, 1]
    ]
    handles += [
        Line2D([], [], lw=0, marker="o", color=ink, ms=7, label="Fitted duration"),
        Line2D(
            [],
            [],
            lw=0,
            marker="|",
            color="#8f9faa",
            mew=2.5,
            ms=14,
            label="Range across four reductions",
        ),
    ]
    fig.legend(
        handles=handles,
        bbox_to_anchor=(0.067, 0.088),
        loc="lower left",
        ncol=4,
        frameon=False,
        labelcolor=ink,
        fontsize=11.7,
        columnspacing=1.6,
    )
    fig.text(
        0.082,
        0.052,
        "Dots use aperture flux corrected for neighboring stellar cycles. Gray ranges show sensitivity to processing choices.",
        fontsize=10.6,
        color=muted,
    )
    fig.savefig("cmstretch.png", dpi=155)


if __name__ == "__main__":
    run()
