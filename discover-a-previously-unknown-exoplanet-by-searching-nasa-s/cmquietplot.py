"""Model dependence of the CM Draconis predictive checks."""

from cmleavecheck import run
import numpy as np
import matplotlib.pyplot as plt


def main():
    fits = [run(g) for g in ["full", "plane", "tilt", "radial"]]
    ink = "#142e46"
    ocean = "#006e74"
    rust = "#b94b21"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.labelcolor": ink,
        }
    )
    fig, axs = plt.subplots(1, 4, figsize=(11.6, 5.9), facecolor="#faf9f5")
    fig.subplots_adjust(left=0.155, bottom=0.30, top=0.69, right=0.965, wspace=0.31)
    fig.text(
        0.05,
        0.89,
        "Can an orbit predict observations left out of the fit?",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.05,
        0.818,
        "Each dot shows a separate reduction of the same TESS exposures. Positive scores favor the transit prediction.",
        fontsize=11.4,
    )
    for j, (ax, k, name, lim) in enumerate(
        zip(
            axs,
            ["early", "late", "g26", "g56"],
            ["2019–20", "2024", "Sector 26", "Sector 56"],
            [(-220, 110), (-680, 395), (-64, 16), (-13, 44)],
        )
    ):
        ax.set_facecolor("none")
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.axvline(0, color="#7893a6", lw=1.1)
        ax.set_xlim(*lim)
        ax.set_ylim(-0.5, 3.5)
        ax.set_yticks(
            [3, 2, 1, 0],
            ["Flexible orbit", "Same plane", "Free tilt", "Free distance¹"]
            if j == 0
            else [""] * 4,
        )
        ax.tick_params(length=0, pad=6)
        ax.set_title(name, loc="center", color=ink, pad=11, fontsize=13, weight="bold")
        for i, rows in enumerate(fits):
            a = np.array([v[k] for v in rows])
            assert (
                np.all(a < 0)
                if k == "g26" or (not i and k in ["early", "late"])
                else np.all(a > 0)
            )
            ax.axhline(3 - i, color="#dce2e0", lw=1, zorder=1)
            ax.scatter(
                a,
                3 - i + np.linspace(-0.16, 0.16, 4),
                s=32,
                color=ocean if a.min() > 0 else rust,
                linewidth=0.5,
                edgecolor="white",
                zorder=2,
            )
        ax.locator_params(axis="x", nbins=4)
        if j == 1:
            ax.set_xticks([-600, -300, 0, 300])
    fig.text(
        0.55,
        0.176,
        "Gain over a local brightness trend in the omitted windows",
        ha="center",
        fontsize=11,
        weight="bold",
    )
    fig.text(
        0.05,
        0.09,
        "¹ Initial distance from the stars’ center of mass can vary. The object’s size is fitted in every model.",
        size=10,
        color="#536979",
    )
    fig.text(
        0.05,
        0.044,
        "CM Draconis   /   NASA TESS   /   Retrospective tests. Horizontal scales differ by column.",
        size=9,
        color="#536979",
    )
    fig.savefig("cmquiet.png", dpi=126)


if __name__ == "__main__":
    main()
