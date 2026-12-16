"""Show the pulse and dip in actual TESS images with a local sky plane removed."""

from cm26sky import np, source
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle


def run():
    rows = source("cm26light.csv")
    t, y, b = np.array([[float(v[k]) for k in ("t", "sap", "back")] for v in rows]).T
    m = (t - 2011) * 1440
    bg = "#f8faf9"
    ink = "#153341"
    light = "#5e747f"
    up = "#ad5a28"
    down = "#20618a"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": light,
            "axes.edgecolor": light,
            "xtick.color": light,
            "ytick.color": light,
        }
    )
    fig = plt.figure(figsize=(11, 6.6), facecolor=bg)
    gs = fig.add_gridspec(
        2,
        3,
        width_ratios=[2.3, 1, 1],
        height_ratios=[1, 1],
        left=0.09,
        right=0.97,
        bottom=0.22,
        top=0.76,
        hspace=0.36,
        wspace=0.23,
    )
    fig.text(0.061, 0.935, "CM DRACONIS     /     SECTOR 26", weight="bold", color=down)
    fig.text(
        0.061,
        0.861,
        "A pulse of light before the disputed dip",
        weight="bold",
        fontsize=19,
    )
    ax = fig.add_subplot(gs[:, 0], facecolor=bg)
    ax.set_title("Aperture light", weight="bold", loc="left", pad=14)
    ax.scatter(m, y / 1000, s=7, c=light, alpha=0.45, edgecolor="none")
    k = np.floor(m / 12)
    ax.plot(
        [np.mean(m[k == j]) for j in np.unique(k)],
        [np.mean(y[k == j]) / 1000 for j in np.unique(k)],
        color=ink,
        lw=1.85,
        zorder=3,
        label="12 min mean",
    )
    ax.axvspan(163, 216, color=up, alpha=0.15)
    ax.axvspan(276, 326, color=down, alpha=0.15)
    ax.text(
        189,
        0.935,
        "Pulse",
        va="top",
        ha="center",
        color=up,
        fontweight="bold",
        transform=ax.get_xaxis_transform(),
    )
    ax.text(
        301,
        0.935,
        "Dip",
        va="top",
        ha="center",
        color=down,
        fontweight="bold",
        transform=ax.get_xaxis_transform(),
    )
    ax.set_xlabel("Minutes after BTJD 2011", labelpad=8)
    ax.set_ylabel("Flux relative to sector median (parts per thousand)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="lower left", frameon=False)
    ax.set_ylim(-4, 10)
    stamps = source("cm26sky_pixels.csv")
    imgs = []
    for i, field in enumerate(("pulse", "dip")):
        label = ["hump", "core"][i]
        a = [r for r in stamps if r["feature"] == label]
        for j, what in enumerate(("measured", "modeled")):
            sub = fig.add_subplot(gs[i, j + 1])
            img = np.full((11, 11), np.nan)
            for v in a:
                img[int(v["row"]), int(v["col"])] = (
                    float(v["model"]) if j else float(v["pixel"]) - float(v["plane"])
                )
            im = sub.imshow(
                img[:9, :10],
                origin="lower",
                cmap="RdBu_r",
                vmin=-400,
                vmax=400,
                interpolation="nearest",
            )
            sub.set_axis_off()
            sub.set_title(
                ("Measured " if j == 0 else "Binary fit, ") + field,
                fontsize=11,
                weight="bold",
                pad=6,
            )
    box = fig.add_axes([0.602, 0.173, 0.318, 0.018])
    cb = fig.colorbar(
        im, cax=box, orientation="horizontal", ticks=[-400, -200, 0, 200, 400]
    )
    cb.ax.tick_params(labelsize=8)
    cb.outline.set_visible(False)
    fig.text(
        0.06,
        0.073,
        "Red marks extra light and blue marks missing light, in parts per million of the aperture total per pixel.",
        size=10,
    )
    fig.text(
        0.06,
        0.032,
        "The images compare each interval with two nearby reference intervals. Both features were identified after inspecting these data.",
        size=9,
        color=light,
    )
    fig.savefig("cm26light.png", dpi=135)
    plt.close(fig)


if __name__ == "__main__":
    run()
