"""Plot the difficult 2020 windows with and without predicted transits."""

from cmwindow import source, np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def plot():
    data = [v for v in source("cmlong_points.csv") if v["way"] == "1"]
    f, axs = plt.subplots(2, 2, figsize=(11.5, 7.55), sharey=True)
    f.subplots_adjust(
        left=0.098, right=0.967, bottom=0.215, top=0.792, wspace=0.10, hspace=0.37
    )
    for ax, (s, t) in zip(axs.ravel(), [(24, 1), (25, 1), (26, -1), (26, 1)]):
        b = [v for v in data if int(v["sector"]) == s and float(v["block"]) * t > 0]
        x, z, model = np.array(
            [[float(v[k]) for k in ["hour", "flux", "model"]] for v in b]
        ).T
        # Reconstruct residuals for the fixed signal, including its own best
        # baseline. Otherwise a free depth would reset the worst mismatches.
        from cmlong import assess, least_squares

        sig = float(
            next(
                r
                for r in source("cmlong.csv")
                if r["way"] == "1"
                and int(r["sector"]) == s
                and float(r["block"]) * t > 0
                and r["order"] == "1"
                and r["reference"] == "6"
                and r["key"] == "sap"
            )["rms"]
        )
        q = least_squares(
            lambda a: (z - model - a[0] - a[1] * x) / sig,
            [0, 0],
            loss="soft_l1",
            f_scale=1.8,
        )
        y = z - q.x[0] - q.x[1] * x
        ax.axhline(0, color="#A6B2B7", lw=0.7)
        ax.scatter(x, y / 1000, color="#728A96", alpha=0.46, s=6, edgecolor="none")
        bins = np.arange(x.min() + 0.1, x.max(), 0.2)
        yp = np.array(
            [
                np.mean(y[abs(x - u) < 0.1]) if sum(abs(x - u) < 0.1) > 2 else np.nan
                for u in bins
            ]
        )
        ax.plot(bins, yp / 1000, color="#0A6472", lw=1.9)
        ax.plot(x, model / 1000, c="#BC5A26", lw=2)
        ax.set_title(
            "Sector "
            + str(s)
            + ("  /  earlier" if t < 0 else "  /  later" if s == 26 else ""),
            loc="left",
            size=12,
            weight="bold",
            color="#1E414E",
        )
        ax.set_ylim(-4.2, 5.5)
        ax.tick_params(length=0, pad=4, labelsize=9)
        ax.spines[:].set_visible(False)
        ax.set_xlim(x.min(), x.max())
    for ax in axs[:, 0]:
        ax.set_ylabel("Parts per thousand", fontsize=10)
    f.text(
        0.049,
        0.923,
        "The same trajectory struggles in sector 26",
        fontsize=19,
        color="#1D394F",
        weight="bold",
    )
    f.text(
        0.049,
        0.867,
        "These windows were excluded from the short-pair fit. The predicted depths and times stay fixed.",
        fontsize=12,
        color="#456372",
    )
    f.text(
        0.535,
        0.149,
        "Hours from the original predicted conjunction",
        ha="center",
        fontsize=11,
    )
    f.legend(
        handles=[
            Line2D(
                [],
                [],
                ls="none",
                marker="o",
                ms=4,
                color="#8B9BA4",
                label="Two-minute exposures",
            ),
            Line2D([], [], lw=2, color="#0A6472", label="12-minute mean"),
            Line2D([], [], lw=2, color="#BC5A26", label="Orbit prediction"),
        ],
        loc="lower left",
        bbox_to_anchor=(0.042, 0.057),
        ncol=3,
        frameon=False,
        fontsize=10,
    )
    f.text(
        0.049,
        0.033,
        "NASA TESS  •  Raw aperture flux relative to adjacent binary cycles and a local line. Points outside the vertical range are omitted.",
        fontsize=9,
        color="#506575",
    )
    f.savefig("cmlongplot.png", dpi=160)


if __name__ == "__main__":
    plot()
