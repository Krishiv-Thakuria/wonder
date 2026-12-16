"""A prospective comparison of the six new fits with and without the disputed TESS visit."""

from cmnext import source, to_utc, np
from datetime import datetime
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter


def run():
    tab = [v for v in source("cmoptionsgrid.csv") if v["cycle"] == "75"]
    t = np.array([float(v["btjd"]) for v in tab])
    x = np.array(
        [
            (datetime.fromisoformat(w) - datetime(2027, 1, 8, 8)).total_seconds() / 3600
            for w in to_utc(t)
        ]
    )
    use = (x > 1.96) & (x < 6.02)
    assert all(int(v["clear"]) == 1 for v in np.array(tab)[use])
    titles = ["Including sector 26", "Leaving out sector 26"]
    subtitles = [
        "Four of six paths give no dip.",
        "All six predict a dip around 3:40 am.",
    ]
    ink = "#14283b"
    bg = "#fbfaf6"
    muted = "#41556a"
    gray = "#d6dcdf"
    colors = ["#3458ac", "#bb4322", "#017870"]
    fig = plt.figure(figsize=(12, 6.4), facecolor=bg)
    fig.text(
        0.075,
        0.921,
        "CM DRACONIS      /      JANUARY 8, 2027      /      BERKELEY, CALIFORNIA",
        fontsize=10.5,
        color=muted,
        weight="bold",
    )
    fig.text(
        0.075,
        0.838,
        "One TESS visit changes the January prediction",
        fontsize=23,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.075,
        0.78,
        "Forecasts for a possible planet crossing one of two red dwarfs. No January measurements have been made.",
        fontsize=11.7,
        color=muted,
    )
    for i, suffix in enumerate(["none", "26"]):
        a = fig.add_axes([0.09 + i * 0.462, 0.282, 0.39, 0.338])
        a.set_facecolor(bg)
        a.spines[:].set_visible(False)
        a.set_xlim(2, 6)
        a.set_ylim(-0.19, 0.016)
        a.set_xticks(np.arange(2, 7), [f"{k} am" for k in range(2, 7)])
        a.yaxis.set_major_locator(MultipleLocator(0.05))
        a.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=2))
        a.tick_params(
            axis="both", length=0, labelsize=10, colors=muted, pad=6, labelleft=not i
        )
        a.grid(axis="y", color=gray)
        a.axvspan(3 + 19 / 60, 3 + 57 / 60, color="#ead7a1", alpha=0.5)
        a.text(
            0, 1.27, titles[i], size=15, color=ink, transform=a.transAxes, weight="bold"
        )
        a.text(0, 1.115, subtitles[i], size=11, color=muted, transform=a.transAxes)
        for j, geom in enumerate(["KY", "Martin", "Morales"]):
            for shape, sty in zip(["low", "shape"], ["-", "--"]):
                y = np.array(
                    [-float(v[geom + "_" + shape + "_" + suffix]) / 10000 for v in tab]
                )
                a.plot(x, y, color=colors[j], alpha=0.93, ls=sty, lw=1.9)
        a.set_xlabel("Pacific standard time", size=10.8, labelpad=8, color=muted)
    fig.text(0.088, 0.12, "Stellar model", fontsize=10.5, color=muted)
    for pos, color, name in zip(
        [0.2, 0.251, 0.34], colors, ["KY", "Martin", "Morales"]
    ):
        fig.text(pos, 0.12, name, color=color, weight="bold", size=10.5)
    fig.text(
        0.46,
        0.12,
        "Solid lines restrict the orbit shape. Dashed lines let it vary.",
        fontsize=10.5,
        color=muted,
    )
    fig.text(
        0.088,
        0.05,
        "Shading marks 3:19–3:57 am. The six paths at right predict at least 0.11% dimming throughout this interval.",
        color=ink,
        size=11,
        weight="bold",
    )
    fig.savefig("cmoptions.png", dpi=128)


if __name__ == "__main__":
    run()
