"""Display forecasts trained on sectors through 59 (excluding 56)."""

from cmrace import np, j, e, p, sets, objective, baseline, proxy, write
from cmshape import source
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def run():
    d = j.data("sap", 6)
    d = d[np.isin(d[:, 4], sets["test"])]
    paths = {
        r["model"]: np.array(
            [float(r["x" + str(i)]) for i in range(8) if r["x" + str(i)]]
        )
        for r in source("cmrace_sap6.csv")
    }
    physical = objective(d, 1, sub=7)[1](paths["forward"])
    clock = proxy(d, paths["free"])
    y = baseline(d) * d[:, 3]
    rows = []
    fg = "#172735"
    blue = "#007a80"
    coral = "#ce5b39"
    fig, axes = plt.subplots(7, 1, figsize=(10.9, 8.9), sharex=True)
    fig.subplots_adjust(left=0.109, right=0.960, top=0.815, bottom=0.143, hspace=0.035)
    for i, (s, ax) in enumerate(zip(sets["test"], axes)):
        keep = d[:, 4] == s
        n = int(round((d[keep, 0].mean() - e) / p))
        dt = (d[keep, 0] - (e + n * p)) * 24
        v = y[keep]
        h = physical[keep]
        c = clock[keep]
        ax.set_facecolor("#f6f8f9" if i % 2 == 0 else "#fcfcfd")
        ax.axhline(0, color="#cfd6da", lw=0.7)
        for k in [-6, -4, -2, 0, 2, 4, 6]:
            ax.axvline(k, c="#dadee2", lw=0.45)
        # Shared bins for comparison between visits. Require at least three samples.
        bins = np.rint(dt * 6)
        points = []
        for b in np.unique(bins):
            use = bins == b
            if sum(use) < 3:
                continue
            x = dt[use].mean()
            val = np.median(v[use])
            rows.append(
                dict(
                    sector=s,
                    cycle=n,
                    hour=x,
                    n=use.sum(),
                    ppm=val,
                    orbit=-np.median(h[use]),
                    free=-np.median(c[use]),
                )
            )
            points.append([x, val / 1000])
        x, z = np.array(points).T
        show = (z >= -2.45) & (z <= 1.37)
        ax.scatter(x[show], z[show], s=9, c=fg, lw=0, alpha=0.76, zorder=3)
        if np.any(~show):
            ax.scatter(
                x[~show],
                np.clip(z[~show], -2.4, 1.26),
                s=11,
                c=fg,
                marker="x",
                lw=0.8,
                zorder=3,
            )
        for segment in np.split(
            np.arange(len(dt)), np.where(np.diff(dt) > 0.07)[0] + 1
        ):
            ax.plot(dt[segment], -h[segment] / 1000, c=blue, lw=1.75, zorder=4)
            ax.plot(
                dt[segment],
                -c[segment] / 1000,
                c=coral,
                lw=1.4,
                ls=(0, (3, 2)),
                zorder=4,
            )
        ax.set_ylim(-2.55, 1.47)
        ax.set_xlim(-8.4, 8.4)
        ax.set_yticks([0, -2], ["0", "−2"])
        ax.tick_params(axis="both", length=0, labelsize=8.2, colors="#5f707b")
        ax.text(
            -0.045,
            0.53,
            "S" + str(s),
            va="center",
            ha="right",
            transform=ax.transAxes,
            color=fg,
            fontweight="bold",
            fontsize=10,
        )
        for spine in ax.spines.values():
            spine.set_visible(False)
    axes[-1].set_xticks(np.arange(-8, 9, 2))
    axes[-1].tick_params(axis="x", pad=7, labelsize=10)
    axes[-1].set_xlabel(
        "Hours from the reference time in each orbit", labelpad=8, color=fg, fontsize=11
    )
    fig.text(
        0.04,
        0.955,
        "CM Draconis   /   Two dips that move together",
        weight="bold",
        fontsize=19,
        color=fg,
    )
    fig.text(
        0.04,
        0.913,
        "Eight earlier visits set each model. These seven later visits were left out of the fits.",
        fontsize=12,
        color=fg,
    )
    handles = [
        Line2D(
            [],
            [],
            marker="o",
            markerfacecolor=fg,
            markeredgecolor="none",
            markersize=5,
            lw=0,
            label="TESS, 10-minute medians",
        ),
        Line2D([], [], color=blue, lw=2, label="One object passing both stars"),
        Line2D(
            [], [], color=coral, lw=1.8, ls="--", label="Two separate periodic dips"
        ),
    ]
    fig.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0.032, 0.842),
        ncol=3,
        frameon=False,
        fontsize=10.5,
        labelcolor=fg,
    )
    fig.text(
        0.04,
        0.039,
        "Brightness change in parts per thousand. Gaps include masked stellar eclipses. Crosses mark clipped values.",
        fontsize=9,
        color="#546370",
    )
    fig.text(
        0.04,
        0.016,
        "Retrospective comparison using the same TESS data. The orbit also misses one of the earlier visits, sector 26.",
        fontsize=9,
        color="#546370",
    )
    fig.savefig("cmrace.png", dpi=153, facecolor="white")
    write("cmracebins.csv", rows)


if __name__ == "__main__":
    run()
