"""Display the fraction of light lost with the 2-minute difference images."""

from emberwhere import targets, read, np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def run():
    stars = read("emberwherestars.csv")
    pix = read("emberwherepix.csv")
    data = read("emberwherecurve.csv")
    ink, soft = "#172d40", "#546879"
    warm, blue = "#f9b458", "#6debe8"
    fig, axes = plt.subplots(
        2, 4, figsize=(13.8, 7.7), gridspec_kw={"height_ratios": [1.6, 1.0]}
    )
    fig.subplots_adjust(
        left=0.078, right=0.964, bottom=0.196, top=0.753, wspace=0.20, hspace=0.24
    )
    for j, k in enumerate(targets):
        ax, cur = axes[:, j]
        looks = [r for r in pix if int(r["field"]) == k and r["which"] == "0"]
        rows = np.array([int(r["row"]) for r in looks])
        cols = np.array([int(r["col"]) for r in looks])
        arr = np.zeros((rows.max() + 1, cols.max() + 1))
        arr[rows, cols] = np.array([float(r["diff"]) for r in looks])
        ax.imshow(arr, cmap="magma", origin="lower", vmin=0, interpolation="nearest")

        def place(tic):
            r = next(r for r in stars if int(r["field"]) == k and int(r["tic"]) == tic)
            return float(r["x"]), float(r["y"])

        a, b = place(k)
        c, d = place([52104042, 61965932, 389926062, 194436153][j])
        ax.set(
            xlim=(a - 3.15, a + 3.15), ylim=(b - 3.15, b + 3.15), xticks=[], yticks=[]
        )
        ax.scatter(a, b, s=151, facecolors="none", edgecolors=blue, lw=2.2)
        ax.scatter(c, d, s=129, marker="+", lw=3.9, c=ink)
        ax.scatter(c, d, s=129, marker="+", lw=2, c=warm)
        ax.set_title("TIC " + str(k), fontsize=13, pad=12, color=ink, weight="bold")
        curve = [r for r in data if int(r["tic"]) == k]
        t = np.array([float(r["phase"]) for r in curve])
        flux = np.array([float(r["median"]) for r in curve])
        x = (t + 0.15) % 1 - 0.15
        order = x.argsort()
        y = (flux / np.percentile(flux, 95) - 1.0) * 100
        cur.axhline(0, lw=0.8, color="#adbac0")
        cur.plot(x[order], y[order], color="#216a80", lw=1.25, marker="o", ms=2.4)
        cur.set(
            xticks=[0, 0.25, 0.5, 0.75],
            xticklabels=["0", ".25", ".50", ".75"],
            xlim=(-0.16, 0.86),
            ylim=(-13, 1),
        )
        cur.tick_params(labelsize=10, labelcolor=soft, length=0, pad=5)
        cur.set_xlabel("Orbital phase tested", color=soft, labelpad=6, fontsize=11)
        if j == 0:
            cur.set_ylabel("Flux change (%)", color=ink, fontsize=11)
        cur.set_facecolor("#f4f7f9")
        for a0 in (ax, cur):
            for sp in a0.spines.values():
                sp.set_visible(False)
    fig.text(
        0.078,
        0.916,
        "Which star is actually dimming?",
        fontsize=25,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.078,
        0.856,
        "TESS difference images    /    Lighter pixels lose more light during the first dip. Each field has its own scale.",
        color=soft,
        fontsize=14,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                color=ink,
                marker="o",
                mfc="none",
                ms=9,
                linestyle="none",
                mew=2,
                mec="#008889",
                label="White dwarf target",
            ),
            Line2D(
                [],
                [],
                marker="+",
                linestyle="none",
                ms=11,
                mew=2,
                color="#cc7b16",
                label="Nearby brighter star",
            ),
        ],
        loc="lower left",
        bbox_to_anchor=(0.065, 0.036),
        ncol=2,
        frameon=False,
        fontsize=12,
        labelcolor=ink,
    )
    fig.text(
        0.57,
        0.068,
        "The curves include light from multiple stars.",
        color=soft,
        fontsize=12,
    )
    fig.savefig("emberwhere.png", dpi=143)


if __name__ == "__main__":
    run()
