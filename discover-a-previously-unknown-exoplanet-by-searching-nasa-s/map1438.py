"""Plot the response fit to lost pixel light relative to each panel's maximum."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

fig, axes = plt.subplots(1, 3, figsize=(12, 5))
fig.subplots_adjust(left=0.075, right=0.98, bottom=0.23, top=0.79, wspace=0.10)
for i, (ax, label, title) in enumerate(
    zip(
        axes,
        ["inner", "b", "c"],
        [
            "2.462 days  /  proposed",
            "5.140 days  /  planet b",
            "9.428 days  /  planet c",
        ],
    )
):
    a = np.load("map1438_" + label + ".npy")
    k, j = np.unravel_index(a.argmax(), a.shape)
    x = np.arange(-20, 21)
    ax.imshow(
        a / a.max(),
        extent=(-20.5, 20.5, -20.5, 20.5),
        origin="lower",
        vmin=0,
        vmax=1,
        cmap="magma",
    )
    ax.contour(
        x,
        x,
        a / a.max(),
        levels=[0.5, 0.8, 0.95],
        colors="white",
        alpha=0.65,
        linewidths=0.75,
    )
    ax.scatter(0, 0, s=180, marker="o", edgecolor="#00ecff", facecolor="none", lw=1.8)
    ax.scatter(j - 20, k - 20, marker="+", c="#151428", s=65, lw=2)
    ax.scatter(-3.839, -13.165, marker="x", s=65, color="#00ecff", lw=1.8)
    ax.set_title(title, fontsize=12, loc="left", pad=9)
    ax.set_xlim(20, -20)
    ax.set_ylim(-20, 20)
    ax.set_xticks([-15, 0, 15])
    ax.set_yticks([-15, 0, 15])
    if i:
        ax.tick_params(labelleft=False)
    else:
        ax.set_ylabel("North offset (arcsec)")
    if i == 1:
        ax.set_xlabel("East offset (arcsec)")
fig.text(
    0.075,
    0.917,
    "TOI-1438    /    Where does the light disappear?",
    fontsize=19,
    weight="bold",
    color="#142736",
)
fig.text(
    0.075,
    0.855,
    "Fits to 38 TESS sectors. Brighter colors indicate a closer match to the pixel pattern, scaled separately for each signal.",
    fontsize=11,
)
fig.legend(
    handles=[
        Line2D(
            [],
            [],
            linestyle="",
            marker=m,
            markersize=9,
            color=c,
            label=t,
            markerfacecolor="none",
            markeredgewidth=1.8,
        )
        for m, c, t in [
            ("o", "#008498", "TOI-1438"),
            ("+", "#151428", "Best fit"),
            ("x", "#008498", "Nearest cataloged neighbor"),
        ]
    ],
    loc="lower center",
    bbox_to_anchor=(0.5, 0.05),
    ncol=3,
    frameon=False,
)
fig.text(
    0.5,
    0.018,
    "Contours show 50%, 80% and 95% of the maximum fit score. They are not confidence regions or telescope photographs.",
    ha="center",
    fontsize=9,
)
fig.savefig("map1438.png", dpi=165)
