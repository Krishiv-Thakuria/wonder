"""Compare every candidate date with visits at the same binary phase."""

from cmwindow import source, np
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt


def run():
    data = source("cmphase_events.csv")
    sec = sorted(set(int(v["sector"]) for v in data))
    f, ax = plt.subplots(figsize=(10.4, 5.8))
    f.subplots_adjust(left=0.116, right=0.963, top=0.746, bottom=0.245)
    ax.axhline(0, color="#A2B3B9", lw=0.9, zorder=0)
    for i, s in enumerate(sec):
        a = [r for r in data if int(r["sector"]) == s]
        points = []
        for j in sorted(set(int(r["shift"]) for r in a)):
            z = [float(r["weak"]) for r in a if int(r["shift"]) == j]
            points.append([j, np.mean(z)])
        j, y = np.array(points).T
        x = np.arange(len(y)) * 0.6 / (len(y) - 1) - 0.30 + i
        ax.scatter(x[j != 0], y[j != 0], s=22, c="#9DB2BE", edgecolor="none", zorder=1)
        ax.scatter(
            x[j == 0], y[j == 0], s=86, c="#BD5224", edgecolor="white", lw=0.6, zorder=3
        )
        rank = int(sum(y >= y[j == 0][0]))
        ax.text(
            i,
            2080,
            f"{rank} of {len(y)}",
            ha="center",
            weight="bold",
            size=10,
            color="#263F4A",
        )
    ax.set_xlim(-0.57, len(sec) - 0.43)
    ax.set_ylim(-1590, 2290)
    ax.set_xticks(np.arange(len(sec)), [f"S{s}" for s in sec])
    ax.set_ylabel("Mean drop across the pair (ppm)", size=11, labelpad=10)
    ax.tick_params(length=0, pad=6, labelsize=10)
    ax.grid(axis="y", color="#E2E9EB", lw=0.5, zorder=-2)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    f.text(
        0.054,
        0.919,
        "Do the dips recur whenever the stars line up this way?",
        size=17.8,
        weight="bold",
        color="#143748",
    )
    f.text(
        0.054,
        0.841,
        "Each group compares dates at the same binary phase. Higher points mean stronger dimming.",
        size=11.6,
        color="#445D69",
    )
    f.legend(
        handles=[
            Line2D([], [], color=c, marker="o", ls="none", ms=s, label=name)
            for c, s, name in [
                ("#BD5224", 8, "Original predicted date"),
                ("#9DB2BE", 6, "Other dates in the same visit"),
            ]
        ],
        ncol=2,
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.043, 0.086),
    )
    f.text(
        0.054,
        0.048,
        "NASA TESS  •  CM Draconis  •  Times run left to right within each sector. Each point uses both predicted crossing windows.",
        size=9,
        color="#4D666F",
    )
    f.savefig("cmrankplot.png", dpi=162)


if __name__ == "__main__":
    run()
