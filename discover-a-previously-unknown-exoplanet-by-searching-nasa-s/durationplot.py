"""Display the first and last eras and all the fitted durations."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt

from chordmodel import Events, np, root, sample

file = Path("chordmodel.csv")
rows = list(csv.DictReader((file if file.exists() else root / file).open()))
colors = ["#317cb7", "#6c5da0", "#cb5528"]
tags = ["2019–20", "2021–22", "2023–24"]
fig = plt.figure(figsize=(10.7, 6.9), dpi=156)
g = fig.add_gridspec(
    2,
    2,
    width_ratios=(1.68, 1),
    left=0.083,
    right=0.962,
    top=0.818,
    bottom=0.185,
    wspace=0.25,
    hspace=0.39,
)
fig.text(
    0.083,
    0.934,
    "TOI-1438  /  Is the transit getting longer?",
    weight="bold",
    size=19,
    color="#182840",
)
fig.text(
    0.084,
    0.883,
    "Known planets   •   TESS two-minute exposures   •   Fits to three observing eras",
    size=11,
    color="#475b72",
)
a = sample("phot")
for j, i in enumerate((2, 1)):
    ax = fig.add_subplot(g[j, 0])
    trend = fig.add_subplot(g[j, 1])
    body = "bc"[i - 1]
    for era in (1, 2, 3):
        r = next(
            r
            for r in rows
            if r["body"] == body
            and int(r["era"]) == era
            and r["data"] == "phot"
            and r["col"] == "1"
        )
        t = Events(a, i, 1, era)
        q = np.array(
            [
                float(r[k])
                for k in ["impact", "bdot", "mid", "mid_rate", "amplitude", "amp_rate"]
            ]
        )
        m, _ = t.shape(q)
        y = t.project(t.y - m) + m
        x = (t.x - q[2]) / 60
        if era != 2:
            c = colors[era - 1]
            order = np.argsort(x)
            ax.plot(x[order], m[order], color=c, lw=2.2, label=tags[era - 1], zorder=3)
            bx = np.arange(-88, 89, 8)
            wt = t.sig**-2
            obs = [
                np.average(y[abs(x - k) < 4], weights=wt[abs(x - k) < 4]) for k in bx
            ]
            ax.scatter(
                bx + (0.55 if era == 3 else -0.55),
                obs,
                color=c,
                s=14,
                alpha=0.78,
                edgecolors="none",
            )
        for u, (key, col, mark, label) in enumerate(
            [("phot", "1", "o", "Corrected"), ("pixel", "1", "s", "52″ aperture")]
        ):
            s = next(
                s
                for s in rows
                if s["body"] == body
                and int(s["era"]) == era
                and s["data"] == key
                and s["col"] == col
            )
            trend.errorbar(
                era + (0.075 if u else -0.075),
                float(s["dur_s"]) / 60,
                yerr=float(s["dur_err"]) / 60,
                marker=mark,
                ms=5.8,
                color=colors[era - 1],
                mfc="white" if u else colors[era - 1],
                capsize=2,
                ls="none",
                label=label if era == 1 else None,
            )
    ax.set(
        xlim=(-92, 92),
        ylim=(-1300, 560),
        ylabel="Flux change (ppm)",
        xticks=np.arange(-80, 90, 20),
    )
    ax.set_title(
        f"Planet {body}   /   Transit profile", loc="left", fontsize=11, weight="bold"
    )
    trend.set(
        xlim=(0.5, 3.5),
        xticks=[1, 2, 3],
        xticklabels=tags,
        ylim=(82, 110) if i == 2 else (49, 77),
    )
    trend.set_title("Total duration (minutes)", loc="left", fontsize=11, weight="bold")
    if j == 1:
        ax.set_xlabel("Minutes from the center fitted in each era")
        ax.legend(loc="lower left", frameon=False, fontsize=8.5)
        trend.legend(
            loc="lower left",
            frameon=False,
            fontsize=8.5,
            ncol=2,
            columnspacing=0.5,
            handletextpad=0.2,
        )
    for panel in [ax, trend]:
        panel.grid(axis="y", alpha=0.18)
        panel.tick_params(labelsize=9, length=0, pad=5)
        panel.spines[["top", "left", "right"]].set_visible(False)
        panel.spines["bottom"].set_color("#b6c4cc")
fig.text(
    0.084,
    0.037,
    "Dots show eight-minute bins. Error bars estimate sector scatter. Both reductions use the same exposures.\nThese measurements alone cannot identify an additional planet.",
    color="#546576",
    size=9,
)
fig.savefig("duration1438.png")
