"""Two-minute pixel check on the strongest two apparent dips in TIC 140045537."""

from emberbridge import Path, read, np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D


def run():
    series = read("glint_series.csv")
    images = read("glint_stamp.csv")
    pos = read("glint_positions.csv")
    fig, axs = plt.subplots(
        2, 2, figsize=(10.3, 6.5), gridspec_kw={"width_ratios": [2.5, 1]}
    )
    fig.subplots_adjust(
        top=0.8, left=0.1, bottom=0.158, right=0.97, hspace=0.37, wspace=0.05
    )
    for row, num in enumerate(["1", "3"]):
        a, b = axs[row]
        tint = "#0E6675"
        brown = "#B34823"
        sample = [s for s in series if s["event"] == num]
        p = pos[int(num) - 1]

        def col(k):
            return np.array([float(v[k]) for v in sample])

        a.axvspan(-5.667, 5.667, color="#E6D6F4", alpha=0.8)
        a.axvspan(6, 21, color="#FDE6C6")
        a.plot(col("d"), col("full") / 1000, ".-", color=tint, lw=1.5, ms=7)
        a.axhline(0, color="#829097", lw=1, ls="--")
        a.grid(axis="y", lw=0.5, alpha=0.4)
        a.set_ylim(-0.8, 6.6)
        a.set_xlim(-26, 36)
        a.set_yticks([0, 2, 4, 6])
        a.set_xticks(np.arange(-20, 31, 10))
        a.spines[:].set_visible(False)
        a.tick_params(length=0, labelsize=10)
        a.text(-25, 5.65, "Event " + num, weight="bold", size=11)
        if row == 1:
            a.set_xlabel("Minutes from the predicted dip center", labelpad=8)
        img = np.array(
            [float(v["excess"]) for v in images if v["event"] == num]
        ).reshape(11, 11)
        b.imshow(
            img,
            origin="lower",
            cmap="inferno",
            vmin=0,
            vmax=900,
            interpolation="nearest",
        )
        b.add_patch(
            Rectangle((4.5, 3.5), 3, 3, fill=False, edgecolor="white", lw=1, ls="--")
        )
        b.scatter(
            float(p["x_wd"]),
            float(p["y_wd"]),
            s=80,
            facecolor="none",
            edgecolor="#8DECFF",
            lw=1.65,
        )
        b.scatter(
            float(p["x_md"]), float(p["y_md"]), marker="+", s=110, c="white", lw=2
        )
        b.set(xlim=(0.5, 8.5), ylim=(2, 10), xticks=[], yticks=[])
    fig.text(
        0.025,
        0.925,
        "A bright flash can look like a dip a few minutes earlier",
        size=18,
        weight="bold",
        color="#152D39",
    )
    fig.text(
        0.026,
        0.865,
        "TESS sector 105   /   WD 2153−512   /   Two strongest events in the proposed 6.32-day sequence",
        size=11,
        color="#435560",
    )
    fig.text(
        0.02,
        0.49,
        "Extra light across all pixels (10³ e⁻/s)",
        size=11,
        rotation=90,
        va="center",
    )
    fig.text(0.813, 0.82, "Excess light", weight="bold", size=11, ha="center")
    fig.legend(
        handles=[
            Rectangle((0, 0), 1, 1, facecolor="#E6D6F4", label="Dip window"),
            Rectangle((0, 0), 1, 1, facecolor="#FDE6C6", label="Image interval"),
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                mec="#237F9B",
                mfc="none",
                label="White dwarf",
            ),
            Line2D(
                [], [], marker="+", ls="", color="black", ms=10, label="Bright neighbor"
            ),
            Line2D([], [], ls="--", lw=1, color="black", label="Original aperture"),
        ],
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.009),
        ncol=5,
        columnspacing=1.55,
    )
    fig.savefig("glint.png", dpi=170)


if __name__ == "__main__":
    run()
