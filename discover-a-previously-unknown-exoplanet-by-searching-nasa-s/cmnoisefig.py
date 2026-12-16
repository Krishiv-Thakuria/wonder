"""Plot the sign and strength of each comparison with correlated noise."""

from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np


def run():
    r = [
        v
        for v in csv.DictReader(Path("cmnoisevisits.csv").open())
        if v["method"] == "correlated"
    ]
    visits = [56, 76, 78, 79, 82, 83, 84, 85, 86]
    rows = [next(v for v in r if int(v["sector"]) == s) for s in visits] + [
        v for v in r if v["sector"] == "26"
    ]
    labels = ["Sector " + str(s) for s in visits] + [
        v["name"].replace("_low", " · simple").replace("_shape", " · flexible")
        for v in rows[9:]
    ]
    y = np.r_[np.arange(9), 10.7 + np.arange(6)]
    ink = "#102a3d"
    muted = "#516573"
    green, coral = "#007e7d", "#d26743"
    fig, ax = plt.subplots(figsize=(10.8, 9.5))
    fig.subplots_adjust(left=0.217, right=0.944, top=0.792, bottom=0.164)
    ax.set(
        xlim=(-25, 30),
        ylim=(16.3, -0.75),
        yticks=y,
        yticklabels=labels,
        xticks=np.arange(-20, 31, 10),
    )
    ax.set_facecolor("#f5f8fa")
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#d8e1e6", lw=1.0)
    ax.axvline(0, c=ink, lw=1.0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(axis="both", length=0, labelcolor=ink, labelsize=11, pad=8)
    for kind, offset, color, label in [
        ("first", -0.16, green, "Earlier interval"),
        ("second", 0.16, coral, "Later interval"),
    ]:
        v = np.array([float(r[kind]) for r in rows])
        ax.barh(y + offset, v, height=0.24, color=color, label=label)
    ax.axhspan(8.6, 10.1, color="white", zorder=2.5)
    ax.text(
        -24.4,
        9.48,
        "Sector 26    /    Six orbits fitted without this visit",
        color=ink,
        fontsize=12,
        weight="bold",
        va="center",
    )
    ax.set_xlabel(
        "Improvement from adding the predicted dip to a local trend",
        fontsize=12,
        color=ink,
        labelpad=11,
    )
    fig.text(
        0.064,
        0.931,
        "The same early visit keeps disagreeing",
        fontsize=22,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.064,
        0.879,
        "CM Draconis    /    TESS aperture light    /    Correlated noise model",
        color=muted,
        fontsize=14,
    )
    ax.legend(
        loc="upper right",
        bbox_to_anchor=(1.0, 1.09),
        frameon=False,
        ncol=2,
        labelcolor=ink,
        fontsize=11,
    )
    fig.text(
        0.064, 0.812, "Earlier orbit prediction", color=ink, fontsize=12, weight="bold"
    )
    fig.text(
        0.064,
        0.058,
        "Positive values favor the dip. The six lower rows reuse the same two intervals.\nThese fit scores can be affected by flares and carry no independent confirmation.",
        fontsize=11.4,
        color=muted,
        linespacing=1.45,
    )
    fig.savefig("cmnoise.png", dpi=127)


if __name__ == "__main__":
    run()
