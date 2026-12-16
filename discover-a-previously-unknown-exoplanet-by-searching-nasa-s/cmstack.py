"""Combine the measured pairs using the physical orbit alone to set centers and widths."""

from cmshape import np, array, statekeys, param, source, short, write, losses, objective
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def make():
    r = next(v for v in source("cmshape.csv") if v["key"] == "sap" and v["way"] == "1")
    data = short("sap")
    t, x, y, sig, sec, tag, num = data.T
    obj, model, base = objective(data, 1, sub=5)
    pars = array(r, param)
    loss = model(pars)
    res = obj(pars) * sig
    points = []
    for i in np.unique(num):
        b = num == i
        center = np.median(t[b] - x[b] * 80 / 1440)
        fine = center + np.arange(-1100, 1101) / 14400
        dips = losses(fine, array(r, statekeys), pars[-1])
        k = np.argmax(dips.max(1))
        v = dips[k]
        hit = fine[v > 0.5 * v.max()]
        assert len(hit) > 0
        mid = (hit[-1] + hit[0]) / 2
        width = (hit[-1] - hit[0]) * 1440
        for a in np.flatnonzero(b):
            points.append(
                dict(
                    sector=int(sec[a]),
                    star=k + 1,
                    time=t[a],
                    offset=(t[a] - mid) * 1440,
                    half_width=width * 0.5,
                    phase=(t[a] - mid) * 2880 / width,
                    ppm=y[a],
                    refitted=res[a] - loss[a],
                    model=-loss[a],
                    error=sig[a],
                )
            )
    write("cmstack.csv", points)


def plot():
    pts = source("cmstack.csv")
    f, axs = plt.subplots(1, 2, figsize=(11.3, 5.4), sharex=True, sharey=True)
    f.subplots_adjust(left=0.106, right=0.958, bottom=0.278, top=0.712, wspace=0.08)
    for k, ax in enumerate(axs):
        a = [v for v in pts if int(v["star"]) == k + 1]
        phase, ppm, model, sec = np.array(
            [[float(q[key]) for key in ["phase", "ppm", "model", "sector"]] for q in a]
        ).T
        o = np.argsort(phase)
        ax.axhline(0, color="#A9B8C0", lw=0.8)
        ax.scatter(phase, ppm, s=4, alpha=0.14, ec="none", c="#64828E", rasterized=True)
        centers = np.arange(-2.8, 2.81, 0.20)

        def group(center):
            good = abs(phase - center) < 0.1
            averages = [np.mean(ppm[good & (sec == s)]) for s in np.unique(sec[good])]
            return (
                np.median(averages),
                np.median(abs(averages - np.median(averages)))
                * 1.86
                / len(averages) ** 0.5,
                np.median(model[good]),
            )

        y, err, fit = np.array([group(c) for c in centers]).T
        ax.plot(centers, fit, c="#C25A23", lw=2.35)
        ax.errorbar(
            centers,
            y,
            yerr=err,
            fmt="o",
            ms=4.3,
            color="#045662",
            ecolor="#317E83",
            lw=1.15,
            capsize=0,
        )
        ax.set_title(
            "Predicted crossing of star " + ("A" if not k else "B"),
            loc="left",
            fontsize=12,
            weight="bold",
            color="#133C51",
            pad=11,
        )
        ax.set_xticks(np.arange(-3, 4))
        ax.set_xlim(-2.88, 2.88)
        ax.set_ylim(-3400, 1900)
        ax.tick_params(length=0, labelsize=10, pad=5, colors="#426271")
        ax.spines[:].set_visible(False)
    axs[0].set_ylabel("Brightness change (ppm)", fontsize=11, labelpad=10)
    f.text(
        0.53,
        0.183,
        "Time from predicted center in half-widths",
        ha="center",
        fontsize=11,
    )
    f.text(
        0.046,
        0.907,
        "One orbit fitted to 26 dips in CM Draconis",
        fontsize=20,
        weight="bold",
        color="#143748",
    )
    f.text(
        0.046,
        0.836,
        "The moving stars set the time and width of each crossing. These are two views of the same unresolved system.",
        size=11,
        color="#3E5967",
    )
    f.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                ms=4,
                color="#AFC2C8",
                ls="none",
                label="Single TESS exposure",
            ),
            Line2D(
                [],
                [],
                marker="o",
                ms=5,
                color="#045662",
                ls="none",
                label="Median across visits",
            ),
            Line2D([], [], color="#C25A23", lw=2, label="Forward orbit fit"),
        ],
        ncol=3,
        loc="lower left",
        bbox_to_anchor=(0.034, 0.085),
        frameon=False,
        fontsize=10,
    )
    f.text(
        0.046,
        0.036,
        "NASA TESS  •  TIC 199574208  •  Vertical bars approximate scatter of the median. Some individual exposures fall outside the plot.",
        size=9,
        color="#506575",
    )
    f.savefig("cmstack.png", dpi=173)


if __name__ == "__main__":
    import sys

    if "--plot" not in sys.argv:
        make()
    plot()
