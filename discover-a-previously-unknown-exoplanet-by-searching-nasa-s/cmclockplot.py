"""Plot observed and calculated times of individual CM Draconis dips."""

from cmwindow import np, source, e, p
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def plot():
    a = [x for x in source("cmpairs.csv") if x["key"] == "sap" and int(x["way"]) == 1]
    table = [x for x in source("cmtimes.csv") if x["key"] == "sap"]
    b = [
        x
        for x in source("cmgeometry.csv")
        if x["key"] == "sap" and x["model"] == "two_clocks"
    ][0]
    ix = np.arange(len(a))
    early = []
    late = []
    for j in a:
        t = sorted([float(x["obs"]) for x in table if x["sector"] == j["sector"]])
        ref = e + int(j["cycle"]) * p
        early.append((t[0] - ref) * 1440)
        late.append((t[1] - ref) * 1440)
    f, axs = plt.subplots(
        3,
        1,
        figsize=(11, 7.9),
        sharex=True,
        gridspec_kw={"height_ratios": [1.1, 1.1, 0.87]},
    )
    f.subplots_adjust(left=0.093, right=0.959, top=0.80, bottom=0.16, hspace=0.3)
    for j, (ax, y, name) in enumerate(
        zip(axs, [early, late], ["Earlier dip", "Later dip"])
    ):
        per = float(b["period" if j == 0 else "second"])
        epoch = float(b["epoch" if j == 0 else "second_epoch"])
        err = np.array([float(v["err" + str(j + 1)]) for v in a])
        ref = np.array([(epoch - e + int(v["cycle"]) * (per - p)) * 1440 for v in a])
        ax.plot(ix, ref, lw=1.7, color="#93989F", ls="--")
        ax.plot(ix, y - err, "_", ms=17, lw=0, mew=2.6, color="#D26020")
        ax.scatter(ix, y, color="#04495C", s=21, zorder=4)
        ax.set_ylabel("Minutes", color="#3D5364", size=10)
        ax.set_title(name, loc="left", weight="bold", size=11, color="#213D51", pad=4)
    ax = axs[2]
    ax.axhline(0, color="#8A9DA5", lw=1)
    for j, marker, c, lab in [
        (1, "o", "#036775", "Earlier"),
        (2, "s", "#7E4D77", "Later"),
    ]:
        ax.scatter(
            ix + (j - 1.5) * 0.18,
            [float(v["err" + str(j)]) for v in a],
            s=25,
            c=c,
            marker=marker,
            label=lab,
        )
    ax.set_title(
        "Time left unexplained by the moving-star model",
        loc="left",
        weight="bold",
        size=11,
        color="#213D51",
        pad=6,
    )
    ax.set_ylabel("Minutes", color="#3D5364", size=10)
    ax.set_ylim(-26, 26)
    ax.set_xticks(ix, [v["sector"] for v in a])
    ax.set_xlabel("TESS observing sector", labelpad=7)
    ax.legend(frameon=False, ncol=2, fontsize=9, loc="upper right", borderaxespad=0.1)
    for ax in axs:
        ax.set_xlim(-0.5, len(ix) - 0.5)
        ax.axvspan(4.5, 11.5, color="#F0F4F5", zorder=-3)
        ax.grid(axis="y", lw=0.45, color="#D3D9DD", zorder=-2)
        ax.tick_params(length=0, pad=5, labelsize=9)
        ax.spines[:].set_visible(False)
    f.text(
        0.046,
        0.93,
        "The dips arrive early or late as the stars move",
        size=19,
        weight="bold",
        color="#15374A",
    )
    f.text(
        0.046,
        0.88,
        "Time from a fixed 27.9332-day schedule. Points and marks in the top panels often overlap.",
        size=11,
        color="#435F69",
    )
    f.legend(
        handles=[
            Line2D(
                [],
                [],
                color="#04495C",
                marker="o",
                ls="none",
                ms=5,
                label="Measured dip",
            ),
            Line2D(
                [],
                [],
                color="#D26020",
                marker="_",
                ms=15,
                mew=2.5,
                ls="none",
                label="Forward moving-star fit",
            ),
            Line2D([], [], color="#93989F", ls="--", label="Two regular clocks"),
        ],
        loc="lower left",
        bbox_to_anchor=(0.034, 0.813),
        ncol=3,
        frameon=False,
        fontsize=10,
    )
    f.text(
        0.046,
        0.063,
        "Shading marks the original comparison dates. These fits reuse all visits shown, including the comparison dates.",
        fontsize=9,
        color="#506575",
    )
    f.text(
        0.046,
        0.036,
        "NASA TESS  •  CM Draconis  •  Times were measured near predictions. The clock comparison is descriptive only.",
        fontsize=9,
        color="#506575",
    )
    f.savefig("cmclockplot.png", dpi=163)


if __name__ == "__main__":
    plot()
