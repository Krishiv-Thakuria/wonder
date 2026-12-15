"""Show the individual contrasts in each telescope at the same published timing."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt


def draw():
    f, axes = plt.subplots(
        1, 2, figsize=(10.8, 4.4), sharey=True, gridspec_kw={"width_ratios": [8, 16]}
    )
    for ax, table, keys, name in zip(
        axes,
        ("visitevents", "visitwindows"),
        [("roll", "line"), ("depth1", "depth2")],
        ["CHEOPS  /  period selected here", "TESS  /  timing fixed"],
    ):
        events = [
            v for v in read(table + "_332064670.csv") if v["rank"] == v["sign"] == "1"
        ]
        x = np.arange(1, len(events) + 1)
        y = np.array([[float(r[k]) for k in keys] for r in events])
        labels = (
            ["With roll terms", "Linear trend"]
            if table == "visitevents"
            else ["Corrected", "Raw"]
        )
        for j, c in enumerate(("#007873", "#b45526")):
            ax.scatter(
                x + (j - 0.5) * 0.24,
                y[:, j],
                s=29,
                c=c,
                marker="o" if j == 0 else "x",
                label=labels[j],
            )
        ax.axhline(0, lw=0.9, color="#747575")
        ax.axhline(100, lw=0.85, ls="--", color="#747575")
        ax.set(xticks=x, xlim=(0, len(x) + 1), xlabel="Event in date order")
        ax.set_title(name, loc="left", fontsize=12, pad=13, weight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(loc="upper right", frameon=False, fontsize=9)
        ax.grid(alpha=0.09)
        ax.set_axisbelow(True)
        print(name, len(y), "mean", y.mean(0), "median", np.median(y, axis=0))
    axes[0].set_ylabel("Loss of light (ppm)")
    axes[1].text(1, 118, "Median CHEOPS loss ≈ 100 ppm", color="#626262", fontsize=9)
    f.tight_layout(pad=1.4)
    f.savefig("visit55.png", dpi=155)


if __name__ == "__main__":
    draw()
