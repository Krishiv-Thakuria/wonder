"""Compare the wave fit and the mean corrected light through the entire claimed orbit."""

from beatlist import read
import matplotlib.pyplot as plt
import numpy as np


def check():
    p = float(read("waveclocks.csv")[0]["period"])
    l, h = read("wave428.csv"), read("waveopp.csv")
    diff = []
    for r in l:
        rows = [
            v
            for v in h
            if v["sector"] == r["sector"]
            and abs(float(v["t"]) - float(r["t"]) - p / 2) < 0.006
        ]
        assert len(rows) <= 1
        if rows:
            diff.append(
                [float(r[key]) - float(rows[0][key]) for key in ("corrected", "raw")]
            )
    z = np.array(diff)
    print(
        "matches",
        len(z),
        "difference",
        z.mean(0),
        "se",
        z.std(0, ddof=1) / np.sqrt(len(z)),
    )


def show():
    a = read("waveprofile.csv")
    d = float(read("waveclocks.csv")[0]["width"]) * 24
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a9bcc4",
            "xtick.color": "#34596e",
            "ytick.color": "#244358",
            "text.color": "#123749",
            "axes.labelcolor": "#19485d",
        }
    )
    fig, axs = plt.subplots(2, 3, figsize=(11.8, 6.6), sharex=True, sharey=True)
    fig.subplots_adjust(
        left=0.095, right=0.969, top=0.742, bottom=0.205, wspace=0.12, hspace=0.41
    )
    fig.text(
        0.045,
        0.907,
        "The proposed 2.624-day orbit spans two waves of starlight",
        size=18,
        fontweight="bold",
    )
    fig.text(
        0.045,
        0.846,
        "TOI-2455   /   TESS measurements in six sectors   /   The fit excludes the shaded interval",
        size=12,
        color="#456476",
    )
    for ax, u in zip(axs.flat, read("wavespec.csv"), strict=True):
        sec = u["sector"]
        rows = [v for v in a if v["sector"] == sec]
        x, y, m = np.array(
            [[float(r[z]) for z in ("hours", "mean", "model")] for r in rows]
        ).T
        ax.axvspan(-1.8 * d, 1.8 * d, color="#ffdfb1", alpha=0.69)
        ax.scatter(x, y / 1e4, color="#226184", s=6, alpha=0.65, edgecolor="none")
        ax.plot(x, m / 1e4, color="#b34d0e", lw=1.65)
        ax.set_xlim(-31.6, 31.6)
        ax.set_xticks([-24, -12, 0, 12, 24])
        ax.set_title("Sector " + sec, loc="left", size=11, fontweight="bold", pad=6)
    fig.text(
        0.036,
        0.477,
        "Brightness change (%)",
        rotation=90,
        ha="center",
        va="center",
        size=11,
    )
    fig.text(0.533, 0.117, "Hours from trial transit center", ha="center", size=11)
    fig.text(
        0.045,
        0.047,
        "Blue points show mean brightness in each phase bin. The orange curve repeats twice per trial orbit and is fitted separately in each sector.",
        size=10,
        color="#456476",
    )
    fig.savefig("wave428.png", dpi=130)
    plt.close()


if __name__ == "__main__":
    check()
    show()
