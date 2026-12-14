"""Draw the actual pixel-fit scores and ratios for the individual Palomar exposures."""

from pathlib import Path
import numpy as np, csv
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(f):
    return list(csv.DictReader(Path(f + "1630.csv").open()))


sky = [r for r in read("map") if r["clock"] == "primary"]
scores = np.array([float(r["score"]) for r in sky]).reshape(45, 45)
rows = [
    r
    for r in read("ground")
    if r["beta"] == "3.0" and r["inner"] == "5.5" and r["filtercode"] in ("zr", "zi")
]
x = np.array([float(r["dt"]) for r in rows[::2]])
z = np.array([float(r["flux0"]) for r in rows])
y = 100 * (1 - z[::2] / z[1::2])
summary = next(
    r
    for r in read("paired")
    if r["beta"] == "3.0"
    and r["inner"] == "5.5"
    and r["band"] == "red"
    and r["minutes"] == "58"
)
navy = "#152943"
teal = "#047e76"
red = "#bb4638"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
    }
)
fig = plt.figure(figsize=(13, 7.1), dpi=138, facecolor="white")
fig.text(0.045, 0.919, "TOI-1630   /   Which star dimmed?", weight="bold", size=23)
fig.text(
    0.045,
    0.858,
    "The 4.57-day dip fits the bright star best. The fainter star shows no clear eclipse on the ground.",
    size=13,
)
ax = fig.add_axes([0.08, 0.245, 0.315, 0.467])
ax.set_title("TESS  ·  Source fit", loc="left", weight="bold", pad=14)
ax.imshow(
    scores,
    origin="lower",
    extent=(-22.5, 22.5, -22.5, 22.5),
    cmap="viridis",
    interpolation="nearest",
)
ax.contour(
    np.arange(-22, 23),
    np.arange(-22, 23),
    scores,
    levels=[5, 15, 35, 55, 70, 75],
    colors="white",
    alpha=0.45,
    linewidths=0.7,
)
ax.scatter(
    0,
    0,
    marker="*",
    s=280,
    facecolors="white",
    edgecolors=navy,
    linewidths=1.4,
    zorder=6,
)
ax.scatter(
    -5.3, -7.4, s=90, facecolors="#ff8a45", edgecolors=navy, linewidths=1.4, zorder=6
)
ax.annotate(
    "Bright star",
    (0, 0),
    (14, 13),
    arrowprops=dict(arrowstyle="-", color="white", lw=1.4, shrinkA=2, shrinkB=9),
    color="white",
    weight="bold",
    ha="center",
    bbox=dict(fc=navy, ec="none", alpha=0.85, pad=3),
)
ax.annotate(
    "Faint star",
    (-5.3, -7.4),
    (-11, -15),
    arrowprops=dict(arrowstyle="-", color="white", lw=1.4, shrinkB=7),
    color="white",
    ha="center",
    weight="bold",
    bbox=dict(fc=navy, ec="none", alpha=0.85, pad=3),
)
ax.set(
    xlim=(22, -22),
    ylim=(-22, 22),
    xlabel="East offset (arcsec)",
    ylabel="North offset (arcsec)",
)
bx = fig.add_axes([0.51, 0.245, 0.444, 0.467])
bx.set_title(
    "Palomar  ·  Faint star in nine red-band pairs", loc="left", weight="bold", pad=14
)
bx.set(
    xlim=(-60, 60),
    ylim=(-23, 17),
    ylabel="Light lost relative to comparison (%)",
    xlabel="Minutes from predicted center",
)
bx.set_yticks([-20, -15, -10, -5, 0, 5, 10, 15])
bx.grid(axis="y", color="#d9e3ec", lw=0.65)
bx.set_axisbelow(True)
bx.axhspan(4.5, 6, facecolor="#f8cabb", alpha=0.85)
bx.text(-57, 7.4, "Estimated eclipse needed at center", color=red, fontsize=10)
bx.axhline(0, color=navy, lw=1.15)
bx.axhline(100 * float(summary["loss"]), color=teal, ls="--", lw=1.5)
bx.scatter(x, y, s=76, c=teal, edgecolor="white", linewidths=1.1, zorder=4)
bx.text(
    -56, -20.9, "Dashed line shows the weighted result, −1.7%", color=teal, fontsize=10
)
for spine in ["right", "top"]:
    bx.spines[spine].set_visible(False)
fig.text(
    0.045,
    0.099,
    "Lighter pixels indicate a better fit across 51 TESS windows. Each dot compares one Palomar exposure with one taken outside the dip.",
    size=10.4,
)
fig.text(
    0.045,
    0.051,
    "The pipeline had already flagged this period. These tests cannot confirm a planet or exclude all blends.",
    size=10.4,
    weight="bold",
)
fig.savefig("test1630.png")
