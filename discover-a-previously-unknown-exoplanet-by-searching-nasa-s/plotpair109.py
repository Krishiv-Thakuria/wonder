"""Contrast two TESS training signals at very similar periods."""

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
from similar import read, np, base
from pathlib import Path
import sys


def main():
    root = Path() if "--local" in sys.argv else base
    sample = read(root / "similarsample.csv")
    parity = read(root / "half109.csv")
    fig, panels = plt.subplots(
        2, 2, figsize=(11.6, 7.1), gridspec_kw={"width_ratios": [1.85, 1]}
    )
    fig.subplots_adjust(
        left=0.106, right=0.976, bottom=0.165, top=0.755, wspace=0.29, hspace=0.58
    )
    ink = "#152f45"
    muted = "#53677b"
    cold = "#007d83"
    warm = "#b65a26"
    faint = "#dae3e9"
    fig.text(
        0.047,
        0.919,
        "Two stars, almost the same period",
        fontsize=21,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.047,
        0.866,
        "TESS training data    /    Relative brightness in parts per million    /    Separate vertical scales",
        fontsize=11,
        color=muted,
    )
    fig.text(
        0.106,
        0.805,
        "LIGHT NEAR THE PREDICTED DIP",
        color=muted,
        fontsize=9.6,
        weight="bold",
    )
    fig.text(
        0.675,
        0.805,
        "DEPTH HALF AN ORBIT AWAY",
        color=muted,
        fontsize=9.6,
        weight="bold",
    )
    for i, (toi, p) in enumerate([("1224", "2.46159"), ("1438", "2.46180")]):
        ax, bx = panels[i]
        for a in (ax, bx):
            a.spines[["top", "left", "right"]].set_visible(False)
            a.spines["bottom"].set_color(faint)
            a.tick_params(length=0, labelcolor=muted, labelsize=9.5, pad=5)
            a.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            a.yaxis.grid(color=faint, lw=0.65)
            a.set_axisbelow(True)
            a.axhline(0, color="#94a9bb", lw=0.8)
        ax.set_title(
            f"TOI-{toi}   /   {p} days",
            loc="left",
            pad=5,
            color=ink,
            weight="bold",
            fontsize=12,
        )
        for degree, col, tag in [
            ("1", warm, "Straight baseline"),
            ("3", cold, "Curved baseline"),
        ]:
            r = [v for v in sample if v["toi"] == toi and v["degree"] == degree]
            hours = sorted({float(v["hours"]) for v in r})
            obs = [
                np.array([float(v["flux"]) for v in r if float(v["hours"]) == t])
                for t in hours
            ]
            y = np.array([v.mean() for v in obs])
            err = np.array([v.std(ddof=1) / len(v) ** 0.5 for v in obs])
            ax.fill_between(
                hours, y - err, y + err, color=col, alpha=0.099, edgecolor="none"
            )
            ax.plot(hours, y, "o-", ms=3.1, lw=1.55, color=col, label=tag)
        ax.set_xticks(range(-3, 4))
        ax.set_xlim(-3.56, 3.56)
        ax.set_ylabel("Brightness (ppm)", color=muted, labelpad=6, fontsize=9.5)
        if i:
            ax.set_xlabel("Hours from prediction", color=muted, fontsize=10)
        if not i:
            ax.legend(
                frameon=False,
                loc="lower left",
                bbox_to_anchor=(0.46, 1),
                ncol=2,
                fontsize=9,
                handlelength=1.4,
                columnspacing=1.15,
                labelcolor=ink,
            )
        rows = [v for v in parity if v["toi"] == toi]
        sec = sorted({v["sector"] for v in rows})
        a = np.array(
            [
                [
                    np.mean([float(v[k]) for v in rows if v["sector"] == s])
                    for k in ["before", "on", "after"]
                ]
                for s in sec
            ]
        )
        level = a.mean(0)
        err = a.std(0, ddof=1) / np.sqrt(len(a))
        bx.set_title(
            f"{len(rows)} triplets across {len(sec)} sectors",
            loc="left",
            pad=5,
            color=ink,
            fontsize=10,
        )
        bx.set_ylabel("Dimming (ppm)", fontsize=9.5, color=muted)
        bx.set_ylim((-90, 2540) if not i else (-42, 129))
        for j in range(3):
            bx.errorbar(
                j,
                level[j],
                err[j],
                fmt="o",
                color=cold if j == 1 else muted,
                lw=1.8,
                capsize=5,
            )
            bx.annotate(
                f"{level[j]:,.0f}",
                (j, level[j] + err[j]),
                xytext=(0, 6),
                textcoords="offset points",
                ha="center",
                color=ink,
                weight="bold",
                fontsize=9,
            )
        bx.set_xticks([0, 1, 2], ["Half before", "Predicted", "Half after"])
        bx.set_xlim(-0.47, 2.47)
    fig.text(
        0.048,
        0.052,
        "Left bands show scatter in the mean across events. Right bars use sector means with the same coverage at all three times.",
        color=muted,
        fontsize=9.4,
    )
    fig.text(
        0.048,
        0.023,
        "The right panels use a straight baseline and fewer events. Neither signal establishes a new planet.",
        color=muted,
        fontsize=9.4,
    )
    fig.savefig("pair109.png", dpi=168)
    if "--local" in sys.argv:
        fig.savefig("small.png", dpi=88)


if __name__ == "__main__":
    main()
