"""Show locations for a known planet and the apparent extra signals, and Gaia measurements."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from audit175 import read
import numpy as np
from matplotlib.lines import Line2D

s = read("grid175.csv")
a = read("historical175.csv")
dark = "#122a42"
accent = "#d24632"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": dark,
        "axes.labelcolor": dark,
        "xtick.color": dark,
        "ytick.color": dark,
        "axes.titleweight": "bold",
    }
)
fig = plt.figure(figsize=(13, 7.4), dpi=120)
fig.text(
    0.049,
    0.919,
    "L 98-59    /    Six apparent periods, one neighbor",
    fontsize=23,
    weight="bold",
)
fig.text(
    0.049,
    0.859,
    "The eclipse pattern repeats every 1.04918 days. All six proposed periods pick out every fifth to tenth eclipse.",
    fontsize=12.4,
)
for j, (tag, label) in enumerate(
    [
        ("c", "Known planet c"),
        ("short", "Deeper eclipse"),
        ("secondary", "Shallower eclipse"),
    ]
):
    ax = fig.add_axes([0.067 + 0.211 * j, 0.323, 0.19, 0.405])
    rows = [r for r in s if r["label"] == tag]
    z = np.array([float(r["score"]) for r in rows]).reshape(48, 43)
    ax.imshow(
        z / z.max(),
        cmap="viridis",
        vmin=0,
        vmax=1,
        origin="lower",
        extent=(-31, 55, -66, 30),
        interpolation="bilinear",
    )
    ax.set_title(label, pad=11, fontsize=12)
    ax.set(
        xlim=(55, -31),
        ylim=(-66, 30),
        xticks=[40, 20, 0, -20],
        yticks=[20, 0, -20, -40, -60],
    )
    if j == 0:
        ax.set_ylabel("North offset (arcsec)")
    else:
        ax.tick_params(labelleft=False)
    ax.scatter(0, 0, marker="*", s=186, facecolors="white", edgecolors=dark, lw=1.2)
    ax.scatter(18.4, -43.3, s=142, facecolors="none", edgecolors="#ff7453", lw=2.2)
ax = fig.add_axes([0.756, 0.342, 0.213, 0.372])
x = np.array([float(q["primary_hours"]) for q in a])
y = 100 * np.array([float(q["loss"]) for q in a])
ax.axvspan(-1.43256 / 2, 1.43256 / 2, color="#ffe3d7")
ax.grid(axis="y", color="#cbd4dc", lw=0.6)
ax.axhline(0, color=dark, lw=0.5)
ax.set_axisbelow(True)
ax.scatter(
    x,
    y,
    c=np.where(abs(x) < 0.717, accent, "#227887"),
    s=34,
    lw=0.8,
    edgecolors="white",
    zorder=4,
)
ax.set(
    xlabel="Hours from predicted eclipse",
    ylabel="Loss from median light (%)",
    xlim=(-13, 13),
    ylim=(-7, 23),
)
ax.set_title("Gaia  ·  Faint neighbor", fontsize=12, pad=11)
for k in ["right", "top"]:
    ax.spines[k].set_visible(False)
fig.text(0.37, 0.273, "East offset (arcsec)", ha="center")
fig.legend(
    handles=[
        Line2D(
            [],
            [],
            marker="*",
            mec=dark,
            mfc="white",
            ms=15,
            linestyle="",
            label="L 98-59",
        ),
        Line2D(
            [],
            [],
            marker="o",
            mec="#ff7453",
            mfc="white",
            ms=9,
            mew=2,
            linestyle="",
            label="TIC 307210845",
        ),
    ],
    ncol=2,
    frameon=False,
    bbox_to_anchor=(0.37, 0.25),
    loc="upper center",
    fontsize=11,
)
fig.text(
    0.049,
    0.119,
    "Each TESS map is scaled to its own best fit. Yellow marks the likely origin of the dip. East is to the left.",
    fontsize=11,
)
fig.text(
    0.049,
    0.066,
    "Both Gaia readings inside the predicted primary eclipse were fainter than all 43 readings outside it.",
    fontsize=11,
    weight="bold",
)
fig.savefig("source175.png")
