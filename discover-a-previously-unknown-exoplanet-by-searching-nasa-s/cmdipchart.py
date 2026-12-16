"""Plot every pair of later CM Dra raw aperture windows, without rejection of in-window data."""

from cmjudge import source, np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def plot():
    a = source("cmresid.csv")
    sec = [76, 78, 79, 82, 83, 84, 85, 86]
    f, axs = plt.subplots(len(sec), 2, figsize=(11.6, 12.5), sharex=True, sharey=True)
    f.subplots_adjust(
        left=0.113, right=0.969, top=0.86, bottom=0.131, hspace=0.084, wspace=0.052
    )
    for i, (s, panels) in enumerate(zip(sec, axs)):
        for j, ax in enumerate(panels):
            v = [r for r in a if int(r["sector"]) == s and int(r["star"]) == 2 - j]
            x, y = np.array([[float(r["offset"]), float(r["sap"]) / 1000] for r in v]).T
            w = float(v[0]["minutes"]) / 2
            ax.axvspan(-w, w, fc="#FDE5C9", zorder=-4)
            ax.axhline(0, lw=0.8, color="#93A4AB", zorder=-3)
            ax.scatter(x, y, s=4, color="#708897", edgecolor="none", zorder=0)
            centers = np.arange(-96, 97, 8)
            z = [y[(x >= k - 4) & (x < k + 4)] for k in centers]
            means = [np.mean(r) if len(r) >= 2 else np.nan for r in z]
            ax.plot(
                centers, means, "o-", markersize=2.7, lw=1.65, color="#005B67", zorder=3
            )
            hi = y > 4
            lo = y < -4
            for h, b, marker in [(hi, 3.84, "^"), (lo, -3.84, "v")]:
                if h.any():
                    ax.scatter(
                        x[h], np.full(h.sum(), b), s=12, color="#A34F27", marker=marker
                    )
            ax.set_xlim(-100, 100)
            ax.set_ylim(-4.25, 4.25)
            ax.set_yticks([-3, 0, 3])
            ax.set_xticks(range(-90, 91, 30))
            ax.tick_params(length=0, pad=4, labelsize=9, colors="#4E676E")
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.spines["bottom"].set_visible(True)
            ax.spines["bottom"].set_color("#D5DDDE")
            if not j:
                ax.text(
                    -0.152,
                    0.50,
                    "S" + str(s),
                    va="center",
                    ha="left",
                    transform=ax.transAxes,
                    weight="bold",
                    size=10,
                    color="#244859",
                )
            if i == 0:
                ax.set_title(
                    ["First predicted crossing", "Second predicted crossing"][j],
                    weight="bold",
                    pad=10,
                    color="#244859",
                    size=12,
                )
    f.text(
        0.05,
        0.947,
        "CM Draconis  /  Two dips in one orbit?",
        size=21,
        weight="bold",
        color="#143748",
    )
    f.text(
        0.05,
        0.909,
        "Each row is a separate visit. The shaded times were predicted from earlier observations.",
        size=12,
        color="#425A66",
    )
    f.text(
        0.54,
        0.091,
        "Minutes from predicted center",
        ha="center",
        fontsize=11,
        color="#244859",
    )
    f.legend(
        handles=[
            Patch(fc="#FDE5C9", label="Predicted window"),
            Line2D(
                [0],
                [0],
                color="#708897",
                marker="o",
                ms=4,
                lw=0,
                label="2-minute exposure",
            ),
            Line2D(
                [0],
                [0],
                color="#005B67",
                marker="o",
                lw=1.65,
                ms=3,
                label="8-minute mean",
            ),
        ],
        loc="lower left",
        bbox_to_anchor=(0.04, 0.048),
        ncol=3,
        frameon=False,
        fontsize=10,
    )
    f.text(
        0.05,
        0.034,
        "Brightness relative to a local trend in parts per thousand. Triangles mark off-scale points. S86 is an extra check.",
        size=9,
        color="#4E676E",
    )
    f.text(
        0.05,
        0.016,
        "NASA TESS  •  TIC 199574208  •  Raw aperture photometry  •  The origin of the pattern is under investigation.",
        size=9,
        color="#4E676E",
    )
    f.savefig("cmdipchart.png", dpi=156)


if __name__ == "__main__":
    plot()
