"""Comparison with known K2 planets and the simulated maximum scores on TESS."""

from checkmissions import table
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import sys


def plot():
    known = table("missionknown")
    trials = table("omitfields")
    ink = "#122e49"
    muted = "#546879"
    teal = "#027b78"
    copper = "#b24e21"
    light = "#d9e4ec"
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(12.6, 5.9), gridspec_kw={"width_ratios": [1.0, 1.3]}
    )
    fig.subplots_adjust(left=0.09, bottom=0.238, right=0.975, top=0.704, wspace=0.31)
    fig.text(
        0.038,
        0.897,
        "Can K2 predict dips in TESS years later?",
        fontsize=21,
        color=ink,
        weight="bold",
    )
    fig.text(
        0.04,
        0.822,
        "126 systems    /    540 TESS light curves    /    3,937 fixed predictions, including brightenings",
        color=muted,
        fontsize=11,
    )
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.yaxis.grid(color=light)
        ax.tick_params(length=0, labelcolor=muted, labelsize=9.7, pad=6)
    a.set_title(
        "Check on 35 known planets",
        color=ink,
        weight="bold",
        fontsize=12,
        pad=13,
        loc="left",
    )
    for i, group in enumerate(["0", "1"]):
        g = sorted(
            [r for r in known if r["first_overlap"] == group],
            key=lambda r: float(r["lower"]),
        )
        xx = np.linspace(i - 0.24, i + 0.24, len(g))
        yy = np.array([float(r["lower"]) for r in g])
        a.scatter(
            xx,
            yy,
            s=33,
            c=np.where(yy >= 3, teal, "#6d879c"),
            linewidth=0.7,
            edgecolors="white",
            zorder=3,
        )
    a.axhline(3, ls="--", lw=1, color=muted)
    a.text(-0.4, 3.55, "Basic threshold", color=muted, fontsize=9)
    a.text(
        -0.4,
        10,
        "7 of 17 matches\nreach a score of 3",
        fontsize=11,
        color=teal,
        weight="bold",
        va="top",
    )
    a.set_xticks([0, 1], ["18 timing misses", "17 timing matches"])
    a.set_ylabel("Weaker TESS score", color=ink)
    a.set_xlim(-0.48, 1.48)
    a.set_xlabel("Leading K2 dip vs. published timing", labelpad=10, color=muted)
    b.set_title(
        "How often can a shifted survey do better?",
        color=ink,
        weight="bold",
        fontsize=12,
        pad=13,
        loc="left",
    )
    for j, c, name in [(0, ink, "Full sample"), (2, teal, "Omit two blends")]:
        m = np.sort([float(r["broad"]) for r in trials if int(r["removed"]) == j])
        x = np.linspace(1, 14, 700)
        frac = 1.0 - np.searchsorted(m, x, side="left") / len(m)
        b.plot(x, frac, color=c, lw=2.5, label=name)
    b.axhline(0.05, ls=":", color=muted)
    b.axvline(3.22504687, color=copper, ls="--", lw=1.1)
    b.scatter([3.225] * 2, [7978 / 8192, 6298 / 8192], color=copper, s=22, zorder=3)
    b.text(
        8.5,
        0.58,
        "Strongest dip in the\noriginal list  •  3.23",
        color=copper,
        fontsize=9.7,
    )
    b.set_xlim(1, 14)
    b.set_ylim(-0.01, 1.05)
    b.set_xticks([2, 4, 6, 8, 10, 12, 14])
    b.yaxis.set_major_formatter(PercentFormatter(1))
    b.set_xlabel("Score threshold", labelpad=10, color=muted)
    b.legend(loc="upper right", frameon=False, labelcolor=ink, fontsize=9.5)
    fig.text(
        0.042,
        0.068,
        "Left, each point uses one star's top prediction without masking known planets. Right, the largest score of either sign in each of 8,192 shifts",
        color=muted,
        fontsize=9.5,
    )
    fig.text(
        0.042,
        0.029,
        "of the original 2,000 masked predictions. The dotted line marks 5%. The sample excluding two blends is a diagnostic after the search.",
        color=muted,
        fontsize=9.5,
    )
    fig.savefig("missions.png", dpi=174)
    if "--preview" in sys.argv:
        fig.savefig("preview.png", dpi=86)


if __name__ == "__main__":
    plot()
