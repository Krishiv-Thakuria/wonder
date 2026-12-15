"""Plot trial windows against two eclipse sequences in the same TESS field."""

from beatlist import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

deep = read("quadpairs.csv")
trial = read("quadmatch.csv")
colors = {0.0: "#849099", 13.27: "#186b89", 14.42: "#be5d27"}
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bcc9cd",
        "text.color": "#182e3e",
        "xtick.color": "#546c79",
        "ytick.color": "#546c79",
        "axes.labelcolor": "#355260",
        "font.size": 10,
    }
)
fig, grid = plt.subplots(
    2,
    2,
    figsize=(11, 5.7),
    sharex="col",
    sharey="row",
    gridspec_kw=dict(width_ratios=[1.65, 1], height_ratios=[1.45, 1.0]),
)
fig.subplots_adjust(
    left=0.105, right=0.975, bottom=0.185, top=0.765, hspace=0.22, wspace=0.11
)
fig.text(
    0.05,
    0.91,
    "Two eclipse sequences can imitate a third orbit",
    fontsize=18,
    weight="bold",
)
fig.text(
    0.05,
    0.842,
    "EPIC 220204960    /    The strongest 6.62-day windows line up with different binaries in each season",
    fontsize=11,
)
for (a, b), name, low, high in zip(
    grid.T, ["TESS sectors 42 and 43", "TESS sector 70"], [2449, 3207], [2497, 3233]
):
    a.set_title(name, loc="left", fontsize=11, fontweight="bold", pad=7)
    for r in trial:
        t = float(r["center"])
        if not low < t < high:
            continue
        c = colors[float(r["series"])]
        a.axvline(t, lw=1, ls=":", color=c, alpha=0.62)
        b.bar(t, float(r["combined_z"]), color=c, width=1.12)
        b.text(
            t,
            float(r["combined_z"]) + 0.13,
            r["cycle"],
            ha="center",
            color=c,
            fontsize=9,
        )
    for r in deep:
        t = float(r["center"])
        if not low < t < high:
            continue
        z = float(r["pdc"]) / 1.0e3
        c = colors[float(r["series"])]
        a.vlines(t, 0, z, color=c, lw=1.5)
        a.scatter(t, z, color=c, s=37, edgecolors="white", linewidth=0.5, zorder=4)
    a.set_xlim(low, high)
    a.set_ylim(7.2, 0)
    b.set_ylim(0, 5.7)
    b.set_xlabel("Time (BTJD)")
    b.ticklabel_format(useOffset=False)
grid[0, 0].set_ylabel("Eclipse depth (ppt)")
grid[1, 0].set_ylabel("Trial score per event")
items = [
    Line2D([0], [0], color=colors[x], marker="o", lw=0, label=s)
    for x, s in [
        (13.27, "13.27-day sequence"),
        (14.42, "14.42-day sequence"),
        (0.0, "Unmatched"),
    ]
]
fig.legend(
    handles=items,
    ncol=3,
    loc="lower left",
    bbox_to_anchor=(0.075, 0.011),
    frameon=False,
)
fig.text(
    0.695, 0.043, "Bar labels give trial cycle numbers.", color="#556b78", fontsize=9.5
)
fig.savefig("quad960.png", dpi=140)
