"""Show all out-of-pair links and the date comparisons on the other visits."""

import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.lines import Line2D


def read(name):
    with Path(name).open() as h:
        return list(csv.DictReader(h))


def draw():
    trials = [
        v
        for v in read("cmblindpairs.csv")
        if v["selection"] == "all" and v["sign"] == "1" and float(v["score"]) > -900
    ]
    dates = [v for v in read("cmblinddates.csv") if v["seed"] == "0"]
    bg = "#fbfaf6"
    ink = "#13283b"
    muted = "#455769"
    highlight = "#c53723"
    alt = "#68879c"
    gray = "#dce1e1"
    fig = plt.figure(figsize=(12.8, 6.65), facecolor=bg)
    fig.text(
        0.066,
        0.922,
        "CM DRACONIS     /     TESS FULL-FRAME PHOTOMETRY",
        size=10,
        weight="bold",
        color=muted,
    )
    fig.text(
        0.066,
        0.848,
        "Four dips point to a 27.93-day orbit",
        size=27,
        color=ink,
        weight="bold",
    )
    fig.text(
        0.066,
        0.783,
        "Each orbit was inferred from two pairs of dips. Only the other visits counted toward its score.",
        size=13,
        color=muted,
    )
    a = fig.add_axes([0.076, 0.24, 0.39, 0.414])
    b = fig.add_axes([0.575, 0.24, 0.384, 0.414])
    for ax in [a, b]:
        ax.set_facecolor(bg)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=8, labelsize=10, colors=muted)
        ax.set_axisbelow(True)
    a.set_title(
        f"{len(trials):,} possible orbits scored",
        fontsize=14,
        color=ink,
        weight="bold",
        loc="left",
        pad=16,
    )
    a.grid(axis="y", color=gray, zorder=0)
    p, z = np.array([(float(r["p"]), float(r["score"])) for r in trials]).T
    a.scatter(p[11:], z[11:], c=alt, alpha=0.55, s=9, linewidths=0)
    a.scatter(p[:11], z[:11], c=highlight, edgecolors=bg, lw=0.65, s=39)
    a.set(xlim=(0, 87), ylim=(min(-5, z.min() - 0.2), 12))
    a.set_xlabel("Period in days", labelpad=10, color=muted, size=11)
    a.set_ylabel("Score on the other visits", labelpad=8, color=muted, size=11)
    a.yaxis.set_major_locator(MultipleLocator(3))
    a.annotate(
        "Top 11 all within\n0.005 days of 27.93",
        xy=(29, 9.7),
        xytext=(43, 8),
        fontsize=11,
        weight="bold",
        color=highlight,
        arrowprops=dict(arrowstyle="-", color=highlight),
    )
    b.set_title(
        "Best orbit against nearby dates",
        fontsize=14,
        color=ink,
        weight="bold",
        loc="left",
        pad=16,
    )
    rng = np.random.default_rng(309)
    sec = sorted({int(r["sector"]) for r in dates})
    for i, s in enumerate(sec):
        q = [v for v in dates if int(v["sector"]) == s]
        ref = [float(v["pooled"]) for v in q if v["cycles"] != "0"]
        val = next(float(v["pooled"]) for v in q if v["cycles"] == "0")
        assert val > max(ref)
        b.scatter(
            ref,
            i + rng.uniform(-0.15, 0.15, len(ref)),
            color=alt,
            s=17,
            lw=0,
            alpha=0.66,
        )
        b.scatter(val, i, color=highlight, s=47, lw=0.6, edgecolors=bg, zorder=4)
    b.axvline(0, color=gray, zorder=0)
    b.set_yticks(range(len(sec)), [f"S{s}" for s in sec])
    b.set_ylim(len(sec) - 0.4, -0.6)
    b.set_xlabel(
        "Combined dimming score for both stars", labelpad=10, color=muted, size=11
    )
    b.legend(
        [
            Line2D([], [], marker="o", ls="none", color=c, ms=6)
            for c in (highlight, alt)
        ],
        ["Predicted", "Same binary phase"],
        loc="upper left",
        bbox_to_anchor=(-0.016, 1.035),
        frameon=False,
        ncol=1,
        fontsize=9,
        labelcolor=ink,
        handletextpad=0.35,
    )
    fig.text(
        0.066,
        0.093,
        "The predicted date ranked first in all 10 comparisons. Each visit offered 14 to 21 dates with usable data.",
        color=ink,
        weight="bold",
        size=11.7,
    )
    fig.text(
        0.066,
        0.043,
        "This is a new analysis of previously studied data. It omits earlier misses, including sector 26. The planet remains unconfirmed.",
        color=muted,
        size=10.7,
    )
    fig.savefig("cmblind.png", dpi=135)


if __name__ == "__main__":
    draw()
