"""Show how background curvature near rotating minima changes the apparent dip."""

from pathlib import Path
import csv, numpy as np
import matplotlib.pyplot as plt


def read(k):
    with Path(__file__).with_name(k + "1860.csv").open() as f:
        return list(csv.DictReader(f))


def main():
    a = read("profile")
    b = read("curve")
    assert len(b) == 28
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    fig.subplots_adjust(left=0.09, right=0.98, wspace=0.25, top=0.73, bottom=0.22)
    fig.text(
        0.04,
        0.9,
        "TOI-1860  /  What is left after modeling the star?",
        fontsize=18,
        color="#132943",
        weight="bold",
    )
    fig.text(
        0.04,
        0.816,
        "The star rotates in about 4.43 days. The search picked a dip every 4.426 days in 28 windows from nine sectors.",
        fontsize=10,
        color="#42516b",
    )
    for i, (ax, tag, title) in enumerate(
        zip(axes, ["line", "curve"], ["Straight baseline", "Cubic baseline"])
    ):
        t = sorted({float(r["hours"]) for r in a if r["model"] == tag})
        profiles = [
            np.array(
                [
                    float(r["flux"])
                    for r in a
                    if r["model"] == tag and float(r["hours"]) == v
                ]
            )
            for v in t
        ]
        y = [v.mean() for v in profiles]
        err = [v.std(ddof=1) / np.sqrt(len(v)) for v in profiles]
        ax.set_title(
            title, loc="left", weight="bold", color="#0e4255", fontsize=13, pad=10
        )
        ax.axhline(0, lw=1, color="#7e8798")
        ax.axvspan(-1.08, 1.08, color="#eeb24a", alpha=0.2)
        ax.errorbar(
            t,
            y,
            yerr=err,
            fmt="o-",
            ms=4,
            elinewidth=1,
            capsize=1.5,
            color="#0c7883",
            lw=1.2,
        )
        ax.set_xlabel("Hours from predicted center")
        ax.set_ylim((-890, 825) if not i else (-238, 206))
        ax.set_xlim(-6.65, 6.65)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#bbbbbb")
        if not i:
            ax.set_ylabel("Corrected brightness residual (ppm)")
    fig.text(
        0.04,
        0.047,
        "Different vertical scales. Shading marks the trial window. Bars show the standard error across available events in each bin.",
        fontsize=9,
        color="#42516b",
    )
    fig.savefig("rotation1860.png", dpi=160)


if __name__ == "__main__":
    main()
