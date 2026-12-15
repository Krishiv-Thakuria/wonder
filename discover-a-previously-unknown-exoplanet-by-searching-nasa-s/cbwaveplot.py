"""All twelve usable held crossings in the two exceptional systems."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from cbflux import np, read


def draw():
    curves = [r for r in read("cbcurves.csv") if r["part"] == "test"]
    rows = [r for r in read("cbwave.csv") if r["part"] == "test"]
    ticks = read("cbwindows.csv")
    assert len(rows) == 12
    fig, axes = plt.subplots(3, 4, figsize=(13.6, 8))
    fig.subplots_adjust(
        left=0.077, right=0.985, bottom=0.095, top=0.793, wspace=0.264, hspace=0.485
    )
    fig.text(
        0.077,
        0.935,
        "Can stellar variability predict the apparent transits?",
        fontsize=19,
        weight="bold",
    )
    fig.text(
        0.077,
        0.89,
        "Every usable crossing in the reserved quarters of the two remaining systems",
        fontsize=12,
        color="#354955",
    )
    fig.text(
        0.077,
        0.845,
        "Points inside each predicted dip were excluded from the fit. Gaps around stellar eclipses are left blank.",
        fontsize=10,
        color="#354955",
    )
    keys = [
        Line2D(
            [],
            [],
            marker="o",
            ls="",
            color="#1d4559",
            label="Training points in this quarter",
        ),
        Line2D([], [], marker="o", ls="", color="#ed6234", label="Withheld"),
        Line2D([], [], color="#169484", lw=2, label="Fit"),
    ]
    keys[0].set_label("Fitting data")
    fig.legend(
        handles=keys,
        ncol=3,
        frameon=False,
        loc="upper right",
        bbox_to_anchor=(0.988, 0.933),
        fontsize=10,
    )
    for ax, r in zip(axes.ravel(), rows):
        same = lambda v: v["kic"] == r["kic"] and v["cycle"] == r["cycle"]
        t, y, mu, fit = np.array(
            [
                [v[k] for k in ("hours", "pdc", "model_pdc", "fit_sample")]
                for v in curves
                if same(v)
            ],
            float,
        ).T
        z = next(x for x in ticks if same(x))
        mask = fit.astype(bool)
        center = np.median(mu)
        y = (y - center) * 0.0001
        mu = (mu - center) * 0.0001
        ax.axvspan(float(z["left"]), float(z["right"]), color="#fff0e3")
        for group in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.60)[0] + 1):
            ax.plot(t[group], mu[group], color="#169484", lw=1.9, zorder=3)
        ax.scatter(t[mask], y[mask], color="#1d4559", s=8, lw=0)
        ax.scatter(t[~mask], y[~mask], color="#ed6234", s=12, lw=0, zorder=4)
        ax.set(xlim=(-25, 25), xticks=[-24, -12, 0, 12, 24])
        ax.set_title(
            "KIC " + r["kic"] + "    /    Q" + r["q"] + "    /    cycle " + r["cycle"],
            fontsize=9.7,
            loc="left",
            weight="bold",
            pad=5,
        )
        ax.tick_params(labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d2dade", alpha=0.55, lw=0.65)
        ax.set_axisbelow(True)
    fig.text(0.53, 0.025, "Hours from predicted midpoint", fontsize=11, ha="center")
    fig.text(
        0.014,
        0.45,
        "Local change in brightness (%)",
        rotation=90,
        fontsize=11,
        va="center",
    )
    fig.savefig("cbwaves.png", dpi=140)


if __name__ == "__main__":
    draw()
