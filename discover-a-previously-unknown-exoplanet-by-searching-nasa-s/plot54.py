"""Show the aperture before and after subtracting the faint outer pixels."""

import csv, numpy as np, matplotlib.pyplot as plt
from measure import write

a = list(csv.DictReader(open("aperture54.csv")))
rows = []
for k in ["293954617", "317597583"]:
    for label in ["primary", "half", "later", "known"]:
        b = [r for r in a if r["label"] == label and r["tic"] == k]
        z = dict(tic=k, label=label, n=len(b))
        for key in ["wide", "faint", "wide_ppm", "wide_diff_ppm", "core_diff_ppm"]:
            x = np.array([float(r[key]) for r in b])
            z[key] = x.mean()
            z[key + "_se"] = x.std(ddof=1) / np.sqrt(len(x))
        rows.append(z)
write("outer54.csv", rows)
fig, axes = plt.subplots(2, 1, figsize=(10.6, 7.3), sharex=True)
fig.subplots_adjust(left=0.117, right=0.96, top=0.755, bottom=0.16, hspace=0.42)
navy = "#122943"
for i, (ax, caption) in enumerate(
    zip(
        axes, ["TOI-1430   /   2.814-day sequence", "TOI-1630   /   4.574-day sequence"]
    )
):
    b = rows[4 * i : 4 * i + 4]
    ax.set_facecolor("#f5f7fa")
    ax.spines[:].set_visible(False)
    ax.axhline(0, color="#a6b1bc", lw=1)
    ax.set_title(caption, fontsize=12, color=navy, loc="left", pad=9, fontweight="bold")
    for j, (key, color, name) in enumerate(
        zip(
            ["wide_ppm", "wide_diff_ppm"],
            ["#a74d29", "#097576"],
            ["Aperture alone", "Faint pixels subtracted"],
        )
    ):
        x = np.arange(4) + 0.135 * (2 * j - 1)
        y = [r[key] for r in b]
        err = [r[key + "_se"] for r in b]
        ax.errorbar(x, y, err, color=color, fmt="o", capsize=4, label=name)
        for u, v in zip(x, y):
            ax.text(
                u,
                v + (84 if v >= 0 else -94),
                str(round(v)),
                ha="center",
                va="center",
                color=color,
                fontsize=10,
                fontweight="bold",
            )
    ax.set_xticks(
        np.arange(4),
        [
            "Proposed dip",
            "Half an orbit later",
            "2.9 hours after dip",
            "Catalog transit",
        ],
    )
    ax.set_ylabel("Depth (ppm)", color=navy)
    ax.set_xlim(-0.46, 3.46)
    ax.set_ylim(-545, 850)
    ax.set_yticks([-400, 0, 400, 800])
    ax.tick_params(length=0, pad=8, labelcolor=navy)
axes[0].legend(loc="lower left", ncol=2, bbox_to_anchor=(-0.02, 1.195), frameon=False)
fig.text(
    0.049,
    0.929,
    "Does the dip survive a background check?",
    fontsize=21,
    color=navy,
    fontweight="bold",
)
fig.text(
    0.05,
    0.871,
    "Only the signal in the lower panel remains. Both catalog transits survive.",
    fontsize=13,
    color=navy,
)
fig.text(
    0.05,
    0.044,
    "TESS target pixels   •   Negative depths indicate brightening. Bars show standard errors across observed events.",
    color=navy,
    fontsize=10,
)
fig.savefig("outer54.png", dpi=145)
