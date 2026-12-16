"""Compare the two related CM Dra predictions on the original and separate observations."""

from cmjudge import source, np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


def plot():
    data = source("cmtrace.csv")
    f, ax = plt.subplots(2, 1, figsize=(10, 5.9), sharex=True)
    f.subplots_adjust(left=0.102, right=0.972, top=0.788, bottom=0.22, hspace=0.15)
    lim = max(abs(float(r["score"])) for r in data if r["both"] != "0")
    for a, w, label in zip(ax, [-1, 1], ["Reverse motion", "Forward motion"]):
        table = [v for v in data if v["way"] == str(w)]
        n = sum(r["phase"] == "search" for r in table)
        ticks = np.arange(len(table))
        a.axvspan(n - 0.5, len(table) - 0.5, color="#F0F4F5", zorder=-3)
        a.axhline(0, color="#748589", lw=0.9, zorder=-1)
        for i, r in enumerate(table):
            if int(r["both"]) < 1:
                a.text(
                    i,
                    0,
                    "×",
                    va="center",
                    ha="center",
                    color="#9D9D9D",
                    backgroundcolor="#FFFFFF",
                    fontsize=11,
                )
                continue
            y = float(r["score"])
            c = "#076D77" if r["phase"] == "search" else "#B45027"
            a.vlines(i, float(r["lo"]), float(r["hi"]), color="#CBD3D5", lw=7.5)
            a.vlines(i, 0, y, color=c, lw=1.8)
            a.scatter(i, y, s=29, color=c, zorder=4)
        a.set_xlim(-0.5, len(table) - 0.5)
        a.set_ylim(-lim - 0.6, lim + 1.4)
        a.grid(axis="y", lw=0.45, alpha=0.27)
        a.spines[:].set_visible(False)
        a.tick_params(length=0, pad=4, labelsize=9)
        a.text(
            0.01,
            0.88,
            label,
            weight="bold",
            size=11,
            color="#223B48",
            transform=a.transAxes,
        )
        a.set_xticks(ticks, [r["sector"] for r in table])
    ax[-1].set_xlabel("TESS observing sector", labelpad=8)
    f.text(
        0.023, 0.484, "Dimming score by sector", rotation=90, va="center", fontsize=11
    )
    f.text(
        0.041,
        0.924,
        "Does the 27.93-day pattern around CM Draconis repeat?",
        fontsize=17,
        weight="bold",
        color="#163747",
    )
    f.text(
        0.041,
        0.854,
        "Positive values indicate dimming at predicted crossings. Both models use the same observations.",
        fontsize=11,
        color="#4B5C62",
    )
    f.legend(
        handles=[
            Patch(color=c, label=v)
            for c, v in [
                ("#076D77", "Training"),
                ("#B45027", "Independent dates"),
                ("#CBD3D5", "Middle 68% at other phases"),
            ]
        ],
        ncol=3,
        loc="lower left",
        bbox_to_anchor=(0.035, 0.045),
        frameon=False,
        fontsize=10,
    )
    f.text(
        0.046,
        0.02,
        "×  No coverage at the predicted times. Scores average both flux reductions at the original period.",
        fontsize=9,
        color="#55656A",
    )
    f.savefig("cmtrace.png", dpi=165)


if __name__ == "__main__":
    plot()
