"""Plot resolved y-band data and the implied fractional eclipse measurements."""

from hashlib import sha256

from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

from warps import fits, folder, np, rows


def draw():
    meta = rows("pairps1meta.csv")
    data = [r for r in rows("pairps1.csv") if int(r["measured"])]
    fig = plt.figure(figsize=(11, 7.2))
    fg = "#132e40"
    teal = "#058481"
    orange = "#c04c22"
    fig.text(
        0.068,
        0.929,
        "The faint neighbor in two earlier exposures",
        fontsize=20,
        color=fg,
        weight="bold",
    )
    fig.text(
        0.069,
        0.881,
        "Pan-STARRS   /   y band   /   May 18, 2011 UTC   •   The two marked measurements are nine minutes apart.",
        fontsize=11.5,
        color="#385468",
    )
    top = fig.add_gridspec(
        1, 3, left=0.069, right=0.974, bottom=0.428, top=0.813, wspace=0.058
    )
    cmap = plt.get_cmap("gray").copy()
    cmap.set_bad("#495f71")
    for i, k in enumerate([1, 2, 3]):
        v = data[k]
        f = folder / v["name"]
        assert sha256(f.read_bytes()).hexdigest() == next(
            r["sha256"] for r in meta if r["name"] == f.name
        )
        image = fits.getdata(f)
        ax = fig.add_subplot(top[0, i])
        ax.imshow(
            np.arcsinh(image[230:300, 217:302] / 60),
            origin="lower",
            cmap=cmap,
            vmin=-0.4,
            vmax=4.85,
            interpolation="nearest",
        )
        ax.add_patch(Circle((42.8, 29.2), 8, edgecolor="#ffb274", lw=1.5, fill=False))
        label = v["utc"][11:19] + " UTC" if i < 2 else "Comparison   /   Sept 6, 2011"
        ax.set_title(label, loc="left", color=fg, fontsize=11.4, pad=7, weight="bold")
        ax.axis("off")
        if not i:
            ax.plot([5, 25], [4, 4], color="white", lw=2.5)
            ax.text(15, 6, "5″", color="white", ha="center", fontsize=10, weight="bold")
    fig.text(
        0.07,
        0.378,
        "How much light did the neighbor lose?",
        color=fg,
        weight="bold",
        fontsize=13,
    )
    ax = fig.add_axes([0.105, 0.126, 0.863, 0.193])
    ax.axhline(0, color="#7793a4", lw=1)
    keys = (
        ("quad", teal, "Local curved background", "o"),
        ("ap", "#264a70", "Aperture", "s"),
    )
    for m, (key, color, desc, symbol) in enumerate(keys):
        for j, r in enumerate(data):
            ax.scatter(
                j + (-0.09 if m == 0 else 0.09),
                float(r[key]),
                color=color,
                marker=symbol,
                s=36,
                zorder=4,
            )
    ps = [
        r
        for r in rows("ps1checks.csv")
        if r["toi"] == "6257" and r["order"] == "1" and r["band"] == "y"
    ]
    level = np.median([float(r["flux"]) for r in ps if int(float(r["mjd"])) != 55699])
    for j, v in enumerate(data):
        ok = [r for r in ps if abs(float(v["mjd"]) - float(r["mjd"])) < 0.00002]
        if ok:
            ax.scatter(
                j,
                100 * (1 - float(ok[0]["flux"]) / level),
                color="#84245d",
                marker="D",
                s=24,
                zorder=5,
            )
    ax.axvspan(0.5, 2.5, color="#fff0dc")
    ax.plot(
        [1, 2],
        [float(data[i]["predicted_corr"]) for i in [1, 2]],
        color=orange,
        marker="x",
        ms=8,
        lw=1.5,
        zorder=6,
    )
    ax.set(
        ylim=(-15, 24),
        xlim=(-0.48, 7.48),
        yticks=[-10, 0, 10, 20],
        xticks=[0, 1.5, 3.5, 5, 6.5],
        xticklabels=["Aug 2010", "May 2011", "Sep 2011", "May 2012", "Sep 2012"],
        ylabel="Light loss (%)",
    )
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=fg, length=0, labelsize=9)
    ax.grid(axis="y", color="#97adbc", alpha=0.35)
    handles = [
        Line2D([], [], ls="", marker=m, color=cl, label=label)
        for _, cl, label, m in keys
    ]
    handles.extend(
        [
            Line2D([], [], ls="", marker="D", color="#84245d", label="Catalog"),
            Line2D(
                [],
                [],
                marker="x",
                color=orange,
                label="Binary fit to corrected TESS data",
            ),
        ]
    )
    fig.legend(
        handles=handles,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.516, 0.025),
        frameon=False,
        fontsize=9.6,
        columnspacing=1.35,
    )
    fig.text(
        0.068,
        0.012,
        "Positive means fainter. Each date shows usable exposures. Actual eclipse depth can differ between the two instruments’ bands.",
        color="#385468",
        fontsize=9,
    )
    fig.savefig("pairps1.png", dpi=142)


if __name__ == "__main__":
    draw()
