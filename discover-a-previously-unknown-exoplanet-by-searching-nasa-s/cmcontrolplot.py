"""Show every target and reference loss on the same scale."""

from compact109 import np, read, base, Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def run():
    f = Path("cmcontrolall.csv")
    a = [r for r in read(f if f.exists() else base / f) if r["column"] == "sap"]
    sectors = sorted(set(int(v["sector"]) for v in a))
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 7.75), sharey=True)
    dark = "#10283b"
    blue = "#1553bc"
    orange = "#bf4e18"
    gray = "#91a5b3"
    colors = {"199574208": blue, "198212955": orange, "199712572": orange}
    fig.subplots_adjust(left=0.09, right=0.979, top=0.79, bottom=0.16, wspace=0.14)
    for j, ax in enumerate(axes):
        for k, s in enumerate(sectors):
            v = [r for r in a if int(r["sector"]) == s]
            d = sorted(set(float(r["peak"]) for r in v))[j]
            block = sorted(
                [r for r in v if float(r["peak"]) == d], key=lambda r: r["tic"]
            )
            if s == 56:
                ax.axhspan(k - 0.47, k + 0.47, color="#eaf2ff", zorder=-1)
            if s == 79 and j == 1:
                ax.axhspan(k - 0.47, k + 0.47, color="#fff2e7", zorder=-1)
            ax.axhline(k + 0.5, color="#e9eef1", lw=0.7, zorder=0)
            for i, r in enumerate(block):
                tic = r["tic"]
                primary = tic == "199574208"
                x = float(r["drop"]) / 1000
                y = k if primary else k + 0.48 * (i / (len(block) - 1) - 0.5)
                if primary:
                    ax.plot([0, x], [y, y], color=blue, lw=1.25, zorder=1)
                ax.scatter(
                    x,
                    y,
                    c=colors.get(tic, gray),
                    s=47 if primary else 25 if tic in colors else 17,
                    marker="D" if primary else "o",
                    edgecolors="white",
                    linewidths=0.45,
                    zorder=5 if primary else 3 if tic in colors else 2,
                )
        ax.axvline(0, color="#4d6779", lw=0.9, zorder=0)
        ax.set(
            xlim=(-2.6, 3.75),
            ylim=(13.6, -0.6),
            yticks=range(len(sectors)),
            yticklabels=[f"S{s}" for s in sectors],
            xticks=np.arange(-2, 4),
        )
        ax.set_title(
            ["First predicted crossing", "Second predicted crossing"][j],
            fontsize=13,
            loc="left",
            color=dark,
            weight="bold",
            pad=10,
        )
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=5, labelsize=10, colors=dark)
    fig.text(
        0.09,
        0.93,
        "Did other stars dim at the same time as CM Draconis?",
        fontsize=20,
        weight="bold",
        color=dark,
    )
    fig.text(
        0.09,
        0.886,
        "Each row shows the same TESS exposures in the binary and 5 to 14 comparison stars on its detector.",
        fontsize=12,
        color="#425c71",
    )
    fig.text(
        0.53,
        0.091,
        "Change in brightness per thousand   ·   positive values indicate dimming",
        ha="center",
        color=dark,
        fontsize=11,
    )
    handles = [
        Line2D([], [], marker=m, color=c, label=t, linestyle="None", markersize=7)
        for m, c, t in [
            ("D", blue, "CM Draconis"),
            ("o", orange, "TIC 198212955 and TIC 199712572"),
            ("o", gray, "Other comparison stars"),
        ]
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.006),
        ncol=3,
        fontsize=11,
        frameon=False,
    )
    fig.savefig("cmcontrol.png", dpi=160)


if __name__ == "__main__":
    run()
