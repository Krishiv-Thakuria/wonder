"""Plot conditional sensitivity and the change on fixed observing dates."""

import matplotlib.pyplot as plt
import numpy as np
from beatlist import read


def run():
    ink = "#172f46"
    blue = "#38699b"
    teal = "#08786a"
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.2, 5.25), gridspec_kw=dict(width_ratios=[0.92, 1.12])
    )
    fig.subplots_adjust(top=0.72, left=0.14, right=0.97, bottom=0.235, wspace=0.39)
    fig.text(
        0.037,
        0.91,
        "Detecting a planet as its star moves",
        weight="bold",
        fontsize=20,
        color=ink,
    )
    fig.text(
        0.038,
        0.839,
        "Kepler calibration   /   Scores use dimming in both raw and corrected measurements",
        fontsize=11.5,
        color=ink,
    )
    for ax in [a, b]:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, labelcolor=ink)
        ax.set_axisbelow(True)
    a.set_title(
        "Original forecasts, remeasured", fontsize=12, loc="left", color=ink, pad=14
    )
    data = [
        v
        for v in read("phasechange.csv")
        if v["search"] == "first" and v["subtract"] == "1"
    ]
    for j, r in enumerate(data):
        x = float(r["old_score"])
        y = float(r["score"])
        if int(r["n"]):
            a.plot([x, y], [j, j], lw=1.6, color="#bccbd7")
            a.scatter(y, j, c=teal, s=59, zorder=5)
        else:
            a.text(0, j, "No coverage", va="center", color=teal, fontsize=10)
        a.scatter(x, j, c=blue, s=49, zorder=3)
    a.set(
        xlim=(-1.5, 22.7),
        ylim=(4.6, -0.6),
        yticks=range(5),
        yticklabels=[
            "Kepler-47 b",
            "Kepler-38 b",
            "KIC 4245897",
            "KIC 5597970",
            "KIC 2860594",
        ],
        xlabel="Training score",
    )
    a.grid(axis="x", color="#e6eaee")
    for label, c, x in [("Original", blue, 0.14), ("Revised", teal, 0.26)]:
        fig.text(x, 0.106, "●  " + label, color=c, fontsize=11)
    b.set_title(
        "Artificial dips at known times", fontsize=12, loc="left", color=ink, pad=14
    )
    table = read("phaseinject.csv")
    data = [
        [
            v
            for v in table
            if int(v["depth"]) == d and int(v["n"]) >= 6 and int(v["nq"]) >= 3
        ]
        for d in [0, 500, 1000, 2000]
    ]
    x = np.arange(4)
    for j, g in enumerate(data):
        z = np.array([float(v["weak"]) for v in g])
        b.scatter(
            j + np.random.default_rng(j).uniform(-0.19, 0.19, len(g)),
            z,
            s=11,
            c=teal,
            alpha=0.54,
            edgecolors="none",
        )
        b.hlines(np.median(z), j - 0.26, j + 0.26, color=ink, lw=2.5)
        b.text(
            j,
            26.1,
            f"{sum(z >= 6)}/{len(z)}",
            ha="center",
            va="center",
            fontsize=10,
            color=ink,
            weight="bold",
        )
    b.axhline(6, c=ink, ls="--", lw=1)
    b.set(
        xticks=x,
        xticklabels=["0", "500", "1,000", "2,000"],
        xlabel="Added depth (parts per million)",
        ylabel="Score at injected time",
        ylim=(-5, 28),
    )
    b.grid(axis="y", color="#e6eaee")
    fig.text(
        0.544, 0.106, "Counts above the dashed threshold of 6", color=ink, fontsize=10
    )
    fig.text(
        0.038,
        0.038,
        "Each dot represents a field with enough coverage. Solid horizontal lines show medians. The injection test supplies the timing.",
        color="#405a6e",
        fontsize=9.8,
    )
    fig.savefig("phaseplot.png", dpi=144)
    plt.close(fig)


if __name__ == "__main__":
    run()
