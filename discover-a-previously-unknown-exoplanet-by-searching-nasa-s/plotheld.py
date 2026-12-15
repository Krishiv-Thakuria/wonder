"""Visualize TESS predictions and the maximum-score checks on reserved sectors."""

import csv
import matplotlib.pyplot as plt
import numpy as np


def table(f):
    with open(f) as h:
        return list(csv.DictReader(h))


def figure():
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b8c6c9",
            "text.color": "#162e3b",
            "axes.labelcolor": "#355260",
            "xtick.color": "#476170",
            "ytick.color": "#476170",
            "font.size": 10,
        }
    )
    fig, ax = plt.subplots(1, 2, figsize=(11, 5))
    fig.subplots_adjust(left=0.085, right=0.97, wspace=0.25, bottom=0.215, top=0.725)
    fig.text(
        0.052,
        0.89,
        "Do the predicted dips return on other dates?",
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.052,
        0.806,
        "60 TESS fields    /    Both flux measurements at the same predicted times    /    Coverage cuts applied",
        fontsize=11,
    )
    for i, a in enumerate(ax):
        long = bool(i)
        trials = table("skipmax.csv" if long else "shifts109.csv")
        label = "full" if long else "all"
        lim = sorted(
            max(float(v[label + "_" + s]) for s in ("dip", "rise")) for v in trials
        )[-409]
        cutoff = max(lim, 3.5 if long else 3.0)
        data = table("skipheld.csv" if long else "held109.csv")
        valid = [
            r
            for r in data
            if (
                int(r["windows"]) >= 3
                if long
                else int(r["cycles"]) >= 6 and int(r["sectors"]) >= 3
            )
        ]
        print("long" if long else "short", len(valid), lim)

        def points(rows, style, label):
            a.scatter(
                [float(r["weak"]) for r in rows],
                [float(r["leave" if long else "omit_sector"]) for r in rows],
                label=label,
                **style,
            )

        a.axhline(2, ls=":", lw=1.0, c="#697982")
        primary = max(
            3.5 if long else 3.0,
            sorted(
                max(float(v["first_" + s]) for s in ("dip", "rise")) for v in trials
            )[-409],
        )
        a.axvline(primary, ls="--", lw=1.2, c="#546770")
        if primary < cutoff:
            a.axvline(cutoff, ls=":", color="#6b8184")
            a.fill_between([primary, cutoff], 2, 5, color="#f3f7ec", zorder=-1)
        a.text(
            primary - 0.12,
            4.12,
            f"Rank one > {primary:.2f}" if not long else "All ranks ≥ 3.50",
            ha="right",
            color="#546770",
            fontsize=9,
        )
        a.fill_between([cutoff, 6], 2, 5, color="#e4f4ec", zorder=-1)
        for sign, name, c in [
            ("-1", "Brightening", "#b9c0c8"),
            ("1", "Dip", "#157681"),
        ]:
            points(
                [
                    r
                    for r in valid
                    if r["sign"] == sign and (sign == "-1" or r["toi"] != "175")
                ],
                dict(s=18, alpha=0.64, c=c, edgecolors="none"),
                name,
            )
        points(
            [r for r in valid if r["toi"] == "175" and r["sign"] == "1"],
            dict(s=45, c="#c0512e", marker="D", edgecolors="white", linewidth=0.6),
            "L 98-59 dips",
        )
        a.set_xlim(-5.0, max(cutoff + 1.0, 5.3))
        a.set_ylim(-5.0, 4.8)
        a.set_xlabel("Weaker reserved score")
        a.set_ylabel("Score after dropping " + ("one event" if long else "one sector"))
        a.set_title(
            "25–300 days" if long else "0.72–25 days",
            loc="left",
            fontweight="bold",
            fontsize=12,
            pad=9,
        )
        a.set_title(f"{len(valid)} predictions", loc="right", fontsize=10, pad=9)
    fig.legend(
        *ax[0].get_legend_handles_labels(), loc="lower center", frameon=False, ncol=3
    )
    fig.savefig("heldtess.png", dpi=150)


if __name__ == "__main__":
    figure()
