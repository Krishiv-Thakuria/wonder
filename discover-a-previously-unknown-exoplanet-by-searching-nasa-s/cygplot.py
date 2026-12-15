"""Reproduce the two-mission veto and sensitivity of the 16 Cyg A timing test."""

import matplotlib.pyplot as plt

from cygvet import read


def run():
    z = read("cygselected.csv")
    trials = read("cygrandom.csv")
    inj = read("cyginject.csv")
    fig, axes = plt.subplots(
        1, 3, figsize=(13.2, 4.9), gridspec_kw={"width_ratios": [1.14, 1, 1]}
    )
    fig.subplots_adjust(left=0.066, right=0.978, bottom=0.18, top=0.72, wspace=0.34)
    fig.text(
        0.065,
        0.91,
        "16 Cygni A   /   Do two telescopes see the same dip?",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.065,
        0.825,
        "16 Kepler quarters and 12 TESS sectors     •     2,050 velocity-based timings     •     8,192 phase randomizations",
        fontsize=11,
        color="#325366",
    )
    for ax, mission, title in zip(axes[:2], ["K", "T"], ["Kepler", "TESS"]):
        ax.set_title(title, loc="left", fontsize=12, weight="bold")
        ax.axhline(0, color="#778795", lw=1)
        for i, c, label in zip(
            ["0", "1", trials[0]["dip_index"]],
            ["#2363ad", "#4b8071", "#c15524"],
            ["Keck timing", "Combined timing", "Best joint timing"],
        ):
            subset = [
                v
                for v in z
                if v["strict"] == "0" and v["index"] == i and v["mission"] == mission
            ]
            assert len(subset) == 4
            ax.plot(
                [24 * float(v["width"]) for v in subset],
                [min(float(v["pdc"]), float(v["sap"])) for v in subset],
                "-o",
                lw=1.8,
                ms=4.5,
                color=c,
                label=label,
            )
        ax.set(
            xlabel="Crossing duration (hours)",
            ylim=(-2.8, 4),
            xticks=[2.16, 2.88, 3.84, 5.088],
            xticklabels=["2.2", "2.9", "3.8", "5.1"],
        )
    axes[0].set_ylabel("Weaker of two brightness scores")
    axes[0].legend(frameon=False, fontsize=8.5, loc="lower left")
    ax = axes[2]
    ax.set_title("If the transit were real", loc="left", weight="bold", fontsize=12)
    depths = [0, 40, 80, 160, 320]
    heights = []
    for dep in depths:
        g = [v for v in inj if int(v["ppm"]) == dep]
        assert len(g) == 32
        for r in g:
            score = min(float(r["kepler"]), float(r["tess"]))
            assert abs(float(r["score"]) - score) < 1.0e-8 and int(r["above"]) == int(
                score >= 3.5
            )
        heights.append(sum(int(v["above"]) for v in g))
    bars = ax.bar(list(map(str, depths)), heights, color="#147d75", width=0.69)
    ax.bar_label(bars, labels=[str(n) + "/32" for n in heights], padding=3, fontsize=9)
    ax.set(
        ylim=(0, 37),
        ylabel="Trials scoring ≥3.5 on both missions",
        xlabel="Added depth (ppm)",
    )
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dae4ec", alpha=0.9)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig("cygplot.png", dpi=155)
    print(heights)


if __name__ == "__main__":
    run()
