"""Two background stars as independent rulers conditional on a single path."""

from cmshape import source, np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


def plot():
    data = source("cmradius.csv")
    blue = "#007779"
    orange = "#ba501f"
    dark = "#162f3f"
    grey = "#4c6573"
    fig, ax = plt.subplots(figsize=(10.5, 6), dpi=145)
    fig.subplots_adjust(left=0.255, right=0.96, top=0.76, bottom=0.22)
    names = []
    ticks = []
    for i, row in enumerate(t for t in data if t["omit"] == "0"):
        y = 5 - i
        b = row["geometry"]
        g = row["group"]
        alt = [
            r
            for r in data
            if r["geometry"] == b and r["group"] == g and r["omit"] != "0"
        ]
        name = {"Martin": "Martin", "KY": "Kalomeni & Yakut", "Morales": "Morales"}[b]
        names.append(name + "  /  " + ("tilted" if g == "tilt" else "in plane"))
        ticks.append(y)
        if i in [1, 3]:
            ax.axhline(y - 0.5, color="#dce3e6", lw=0.9)
        for k, c, d, marker in [("A", blue, 0.12, "o"), ("B", orange, -0.12, "D")]:
            v = float(row[k])
            u = [float(a[k]) for a in alt]
            ax.plot([min(u), max(u)], [y + d, y + d], lw=2, c=c, alpha=0.5)
            ax.scatter(v, y + d, s=48 if k == "A" else 38, marker=marker, c=c, zorder=3)
            ax.text(
                max(v, max(u)) + 0.055,
                y + d,
                f"{v:.2f}",
                va="center",
                size=9,
                color=c,
                weight="bold",
            )
    ax.set_yticks(ticks, names)
    ax.set_ylim(-0.47, 5.47)
    ax.set_xlim(0.8, 3.88)
    ax.set_xticks(np.arange(1, 3.51, 0.5))
    ax.tick_params(labelcolor=dark, length=0, pad=8)
    ax.grid(axis="x", color="#dce3e6", lw=0.8)
    ax.spines[["top", "bottom", "left", "right"]].set_visible(False)
    ax.set_xlabel(
        "Inferred radius of the crossing object  (Earth radii)", color=dark, labelpad=10
    )
    fig.text(
        0.057,
        0.913,
        "CM Draconis    /    Does the same size work for both stars?",
        size=17,
        weight="bold",
        color=dark,
    )
    fig.text(
        0.058,
        0.848,
        "Seven 2024 visits   ·   Six trajectories fitted on earlier visits",
        size=11,
        color=grey,
    )
    handles = [
        Line2D([], [], marker=m, ms=7, color=c, ls="none", label="Star " + k)
        for k, m, c in [("A", "o", blue), ("B", "D", orange)]
    ]
    fig.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(0.956, 0.90),
        ncol=2,
        frameon=False,
        fontsize=11,
    )
    fig.text(
        0.058,
        0.052,
        "Lines show the range after omitting each visit in turn. The fit allowed radii up to 3.5 Earth radii.",
        size=10,
        color=grey,
    )
    fig.savefig("cmradius.png", facecolor="white")


if __name__ == "__main__":
    plot()
