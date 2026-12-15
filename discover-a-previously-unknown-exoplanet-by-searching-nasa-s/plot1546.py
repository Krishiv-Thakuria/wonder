"""Light modulation and apparent shifts in the measured centers of eclipses."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt


def column(rows, k):
    return np.array([float(v[k]) for v in rows])


a = read("fold1546.csv")
x = column(a, "phase")
v = column(a, "median_ppm") / 1e4
r = read("slopes1546.csv")
s = column(r, "slope") / 1e4
y = column(r, "timing")
out = column(r, "slope_predict")
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#b8c6c9",
        "text.color": "#162e3b",
        "axes.labelcolor": "#355260",
        "xtick.color": "#476170",
        "ytick.color": "#476170",
        "font.size": 10.5,
    }
)
fig, (p, q) = plt.subplots(1, 2, figsize=(11, 4.8))
fig.subplots_adjust(left=0.088, right=0.97, wspace=0.285, bottom=0.21, top=0.735)
fig.text(
    0.042,
    0.905,
    "A repeating dip with a second minimum halfway through",
    fontsize=17,
    weight="bold",
)
fig.text(
    0.042,
    0.82,
    "KOI-1546     /     Kepler training quarters     /     The reported 0.91757-day eclipse is masked at left",
    fontsize=11.5,
)
p.axvspan(-0.04 / 1.82325, 0.04 / 1.82325, color="#fce3ce")
p.axvspan(0.5 - 0.04 / 1.82325, 0.5 + 0.04 / 1.82325, color="#fce3ce")
p.plot(np.r_[x - 1, x, x + 1], np.tile(v, 3), "o-", c="#007c76", lw=1.9, ms=3.4)
p.set(
    xlim=(-0.18, 0.82),
    xlabel="Phase of the 1.82325-day prediction",
    ylabel="Median brightness change (%)",
)
p.set_title(
    "Two broad dips per proposed orbit",
    loc="left",
    weight="bold",
    fontsize=11.5,
    pad=11,
)
q.axhline(0, lw=0.8, color="#cad0d6")
q.scatter(s, y, s=11, color="#466980", alpha=0.36, edgecolors="none")
grid = np.linspace(np.quantile(s, 0.01), np.quantile(s, 0.99), 70)
q.plot(grid, np.polyval(np.polyfit(s, out, 1), grid), color="#c0542a", lw=2.4)
q.set(
    xlabel="Brightness slope outside eclipse (% per day)",
    ylabel="Timing shift (minutes)",
)
q.set_title(
    "Fading light predicts a later eclipse",
    loc="left",
    weight="bold",
    fontsize=11.5,
    pad=11,
)
fig.text(
    0.042,
    0.037,
    "Orange bands mark predicted windows. The line summarizes predictions from fits that omit each quarter in turn.",
    fontsize=10,
    color="#375168",
)
fig.savefig("slope1546.png", dpi=145)
