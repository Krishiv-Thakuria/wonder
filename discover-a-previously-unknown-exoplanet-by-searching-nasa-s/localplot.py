"""Plot how the identical 84-field alignments compare with and without field scaling."""

from beatlist import read
import matplotlib.pyplot as plt
import numpy as np


def plot():
    peaks = read("localmax84.csv")
    results = read("local84.csv")
    fields = ["364186197", "317597583", "229650439", "237204346"]
    labels = ["TOI-1408", "TOI-1630", "TOI-1438", "TOI-6257"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.6), sharey=True)
    for ax, key, title in zip(
        axes, ["direct", "centered"], ["Original score", "Relative to each star"]
    ):
        mx = np.sort(
            [
                float(r["maximum"])
                for r in peaks
                if r["method"] == key and r["rep"] != "0"
            ]
        )
        ax.axvspan(min(mx), max(mx), alpha=0.11, color="#536374")
        data = {
            r["tic"]: float(r["score"])
            for r in results
            if r["method"] == key and r["sign"] == "1"
        }
        ax.scatter(mx, np.linspace(-0.12, 0.12, 32), s=27, c="#535968", alpha=0.74)
        for i, k in enumerate(fields):
            v = data[k]
            c = "#166783" if i < 2 else "#bd4e21"
            ax.scatter([v], [4 - i], s=65, c=c)
            ax.text(v, 4 - i + 0.19, f"{v:.2f}", ha="center", color=c, fontsize=9)
        ax.set_title(title, loc="left", weight="bold", pad=12)
        ax.set(
            yticks=np.arange(5),
            yticklabels=["Shifted maxima"] + labels[::-1],
            ylim=(-0.45, 4.65),
        )
        ax.set_xlabel(
            "Search score"
            if key == "direct"
            else "Distance from field mean in standard deviations"
        )
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="y", alpha=0.22)
        ax.set_axisbelow(True)
        ax.margins(x=0.1)
    fig.tight_layout(pad=1.4)
    fig.savefig("local84.png", dpi=155)


if __name__ == "__main__":
    plot()
