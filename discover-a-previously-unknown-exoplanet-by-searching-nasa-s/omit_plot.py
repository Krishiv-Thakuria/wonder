"""Compare predictions from overlapping omission folds by individual transit."""

import numpy as np, csv
import matplotlib.pyplot as plt


def read(name):
    rows = list(csv.DictReader(open(name + ".csv")))
    return np.array(
        [[float(r[k]) for k in ("sector", "mid", "corrected", "raw")] for r in rows]
    ).T


s, t, cor, raw = read("refined")
_, _, box, _ = read("omitted")
fig, ax = plt.subplots(figsize=(10, 4.9))
fig.subplots_adjust(top=0.74, left=0.10, right=0.97, bottom=0.21)
fig.text(
    0.10, 0.91, "Does the dip repeat in the data left out?", size=18, weight="bold"
)
fig.text(
    0.10,
    0.84,
    "TOI-4298 field    /    Each prediction uses the other five TESS sectors    /    12 usable windows",
    size=11,
    color="#425469",
)
x = np.arange(len(t))
for i, k in enumerate(np.unique(s)):
    j = x[s == k]
    if i % 2 == 0:
        ax.axvspan(min(j) - 0.5, max(j) + 0.5, color="#eef3f6")
    ax.text(j.mean(), 455, f"Sector {int(k)}", ha="center", size=9)
ax.axhline(0, c="#748595", lw=1)
ax.scatter(
    x - 0.19,
    box,
    marker="o",
    edgecolors="#658295",
    facecolors="none",
    label="Initial timing, corrected flux",
)
ax.scatter(x, cor, c="#005a70", s=42, label="Refined timing, corrected flux")
ax.scatter(
    x + 0.19, raw, c="#c9541c", marker="D", s=26, label="Refined timing, raw flux"
)
ax.set_xticks(x, [f"{v:.1f}" for v in t], fontsize=9)
ax.set_xlim(-0.5, len(x) - 0.5)
ax.set_ylim(-315, 510)
ax.set_xlabel("Predicted center after refinement (BTJD)")
ax.set_ylabel("Dimming (parts per million)")
ax.spines[["right", "top", "bottom"]].set_visible(False)
ax.legend(
    loc="lower center", bbox_to_anchor=(0.5, -0.39), ncol=3, frameon=False, fontsize=9
)
fig.savefig("omitted.png", dpi=170)
