"""Fold genuine 2-minute fluxes, giving each covered event one vote per bin."""

from transit1438 import model, fit, np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator


def bins(a, col, width):
    t = np.rint(a[:, 0] * 1440 / width)
    out = []
    for j in range(-180 // width, 180 // width + 1):
        b = a[t == j]
        _, i = np.unique(b[:, 3], return_inverse=True)
        y = np.bincount(i, weights=b[:, col]) / np.bincount(i)
        out.append([j * width / 60, y.mean(), y.std(ddof=1) / np.sqrt(len(y))])
    return np.array(out).T


a = np.load("segments1438.npy")
q = fit(a)
fig = plt.figure(figsize=(11.5, 7.5), facecolor="#f6f7f9")
grid = fig.add_gridspec(
    2,
    3,
    height_ratios=[2.2, 1],
    left=0.10,
    right=0.97,
    bottom=0.14,
    top=0.82,
    hspace=0.44,
    wspace=0.22,
)
dark = "#122943"
blue = "#147584"
axes = [fig.add_subplot(grid[0, :])] + [fig.add_subplot(grid[1, i]) for i in range(3)]
for i, ax in enumerate(axes):
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color="#e1e6ec")
    ax.axhline(0, color="#8898a5", lw=0.85)
    ax.tick_params(labelcolor=dark, length=0, pad=6)
    ax.set(xlim=(-3.1, 3.1), ylim=(-225, 170) if i else (-185, 112))
    if i == 0:
        for col, color, label in [
            (1, "#a36c43", "Raw aperture"),
            (2, blue, "Corrected"),
        ]:
            x, y, e = bins(a, col, 10)
            ax.errorbar(
                x + (col - 1.5) * 0.04,
                y,
                e,
                fmt="o",
                color=color,
                ms=4,
                lw=1,
                label=label,
            )
        ax.legend(frameon=False, loc="lower left", ncol=2)
        ax.set_ylabel("Relative flux (ppm)", color=dark)
    else:
        m = [a[:, 4] < 27, (a[:, 4] >= 27) & (a[:, 4] < 70), a[:, 4] >= 70][i - 1]
        b = a[m]
        x, y, e = bins(b, 2, 20)
        ax.errorbar(x, y, e, fmt="o", color=blue, ms=3, lw=1)
        ax.set_title(
            f"Sectors {int(b[:, 4].min())}–{int(b[:, 4].max())}",
            fontsize=11,
            color=dark,
        )
        if i == 1:
            ax.set_ylabel("Corrected (ppm)", color=dark)
    s = np.zeros((501, 4))
    s[:, 0] = np.linspace(-0.13, 0.13, len(s))
    s[:, 3] = 400
    ax.plot(s[:, 0] * 24, model(s, q), color=dark, lw=1.6)
fig.text(
    0.095,
    0.92,
    "TOI-1438   /   A shallow dip every 2.4618 days",
    size=22,
    weight="bold",
    color=dark,
)
fig.text(
    0.097,
    0.865,
    "TESS  •  TIC 229650439     |     Known transits masked     |     Candidate signal, origin unverified",
    size=12,
    color=blue,
)
fig.text(
    0.54, 0.065, "Hours from predicted mid-transit", ha="center", color=dark, size=12
)
fig.text(
    0.097,
    0.014,
    "Points show event averages ± one standard error. The same fitted transit profile is shown in all panels. Both fluxes use the same exposures.",
    size=9,
    color=dark,
)
fig.savefig("toi1438.png", dpi=160)
