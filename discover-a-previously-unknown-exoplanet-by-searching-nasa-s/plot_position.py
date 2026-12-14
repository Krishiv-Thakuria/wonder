"""Location of the lost light, and recovery distribution with real noise and a known synthetic source."""

import numpy as np
from scipy.ndimage import gaussian_filter
import csv
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

rows = list(csv.DictReader(open("map6257.csv")))
grid = np.arange(-18, 19)
x, y = np.meshgrid(grid, grid)
z = np.array([float(r["score"]) for r in rows]).reshape(x.shape)
r = rows[int(np.argmax(z))]
peak = (float(r["east"]), float(r["north"]))
star = list(csv.DictReader(open("neighbors6257.csv")))[1]
other = (float(star["east"]), float(star["north"]))
sim = [v for v in csv.DictReader(open("placements6257.csv")) if v["source"] == "target"]
locations = np.array([[float(v[k]) for k in ("east", "north")] for v in sim])
edges = np.arange(-18.5, 19.5)
hist = np.histogram2d(*locations.T, bins=(edges, edges))[0].T
density = gaussian_filter(hist, 1.0)
cmap = LinearSegmentedColormap.from_list(
    "relative", ["#101e37", "#1b4462", "#237f8a", "#6abea6", "#e0efb9"]
)
navy = "#102640"
fig, axes = plt.subplots(1, 2, figsize=(11.7, 7.6))
fig.subplots_adjust(left=0.087, right=0.976, bottom=0.215, top=0.806, wspace=0.18)
for ax, data, title in zip(
    axes,
    [z, density],
    ["Observed dip  ·  Location fit", "Simulated dip on the bright star"],
):
    ax.pcolormesh(x, y, data, shading="nearest", cmap=cmap)
    ax.contour(
        x,
        y,
        data,
        levels=np.linspace(0.15, 0.95, 6) * data.max(),
        colors="white",
        linewidths=0.55,
        alpha=0.38,
    )
    ax.set(
        aspect="equal",
        xlim=(18.5, -18.5),
        ylim=(-18.5, 18.5),
        xticks=np.arange(-15, 16, 5),
        yticks=np.arange(-15, 16, 5),
    )
    ax.set_title(title, loc="left", fontweight="bold", fontsize=13, color=navy, pad=10)
    for xy, marker, size, color, fc in [
        ((0, 0), "*", 17, "#081429", "white"),
        (other, "o", 9, "#081429", "#ffaf5d"),
        (peak, "X", 12, "#081429", "#ff6970"),
    ]:
        ax.plot(*xy, marker=marker, markersize=size, mec=color, mew=1.25, mfc=fc, ls="")
    ax.tick_params(length=0, pad=6, labelcolor=navy)
    ax.set_xlabel("East offset (arcseconds)", color=navy, labelpad=6)
    ax.spines[:].set_visible(False)
axes[0].set_ylabel("North offset (arcseconds)", color=navy, labelpad=6)
angles = np.linspace(0, 2 * np.pi, 200)
axes[1].plot(
    np.cos(angles) * np.linalg.norm(peak),
    np.sin(angles) * np.linalg.norm(peak),
    ls="--",
    color="white",
    lw=1.4,
)
fig.text(
    0.04,
    0.928,
    "TOI-6257   /   Where did the light drop?",
    fontsize=21,
    fontweight="bold",
    color=navy,
)
fig.text(
    0.04,
    0.873,
    "The best fit lies 7.6 arcseconds from the bright star. In tests with a dip on that star, 30% landed at least as far away.",
    fontsize=11.7,
    color=navy,
)
fig.legend(
    axes[0].lines,
    ["Bright star", "Known companion", "Best fit to observed dip"],
    frameon=False,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.091),
    ncol=3,
    fontsize=12,
    labelcolor=navy,
)
fig.text(
    0.5,
    0.056,
    "Lighter areas mark better fits on the left and more frequent recoveries on the right. The dashed circle marks the observed distance.",
    ha="center",
    fontsize=10.5,
    color=navy,
)
fig.text(
    0.5,
    0.022,
    "TESS   •   40 measured windows across 29 sectors   •   5,000 combinations of shifted windows   •   East is on the left",
    ha="center",
    fontsize=10,
    color=navy,
)
fig.savefig("position6257.png", dpi=140)
