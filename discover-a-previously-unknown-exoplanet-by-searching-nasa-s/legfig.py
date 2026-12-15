"""Visualize the locked velocity test, including known companions and aliases."""

import matplotlib.pyplot as plt
import numpy as np

from beatlist import read


def run():
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.5, 4.85), gridspec_kw={"width_ratios": [1.18, 1]}
    )
    fig.subplots_adjust(left=0.074, right=0.977, bottom=0.18, top=0.76, wspace=0.27)
    fig.text(
        0.073,
        0.92,
        "Predicting stellar motion with a second telescope",
        weight="bold",
        fontsize=17,
    )
    fig.text(
        0.073,
        0.85,
        "Keck / HIRES predictions tested on 11,435 separate APF nights",
        color="#435363",
        fontsize=12,
    )
    for tag, c, name in [
        ("leg", "#b84c1f", "Additional periods"),
        ("legctrl", "#147c85", "Known-period controls"),
    ]:
        data = read(tag + "test.csv")
        ref = [float(r["value"]) for r in read(tag + "max.csv")]
        idx = sorted(
            [float(r["stat"]) for r in data if tag == "leg" or r["known"] == "1"],
            reverse=True,
        )
        x = np.arange(1, len(idx) + 1)
        a.axhline(np.percentile(ref, 95), color=c, ls="--", lw=1.3)
        a.scatter(x, idx, color=c, s=15, label=name, zorder=4)
        print(tag, len(idx), round(np.percentile(ref, 95), 5))
    a.set(
        xscale="log", xlabel="Rank in each set", ylabel="Signed APF score", ylim=(-4, 7)
    )
    a.legend(frameon=False, loc="lower left", fontsize=9)
    a.text(
        0.98,
        0.94,
        "Dashed lines show the 95th\npercentile of null maxima",
        transform=a.transAxes,
        ha="right",
        va="top",
        fontsize=9,
    )
    rows = read("legexplain.csv")
    labels = []
    for i, (k, rank) in enumerate(
        [("74156", "1"), ("187123", "2"), ("187123", "3"), ("156668", "3")]
    ):
        v = next(
            r
            for r in rows
            if r["name"] == k and r["inst"] == "apf" and r["rank"] == rank
        )
        labels.append(
            "HD " + k + "   /   " + format(float(v["period"]), ".3f") + " days"
        )
        b.text(0.025, 3 - i + 0.31, labels[-1], fontsize=10, color="#192931")
        for j, (field, color, label) in enumerate(
            [
                ("raw_fraction", "#163650", "Measured"),
                ("catalog_fraction", "#d09d3a", "Known orbits alone"),
            ]
        ):
            b.barh(
                3 - i + 0.09 - 0.19 * j,
                float(v[field]),
                height=0.16,
                color=color,
                label=label if i == 0 else None,
            )
    b.set(
        yticks=[],
        ylim=(-0.5, 4.23),
        xlim=(-0.07, 1.55),
        xlabel="Projection onto Keck wave  /  predicted amplitude",
    )
    b.legend(frameon=False, loc="upper left", ncol=2, fontsize=9, handlelength=1)
    for ax in [a, b]:
        ax.grid(axis="y" if ax == a else "x", color="#e3e9ec", lw=0.7)
        ax.set_axisbelow(True)
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig("legfig.png", dpi=160)


if __name__ == "__main__":
    run()
