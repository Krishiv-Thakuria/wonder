"""Plot model-dependent predictions and the measured paired loss."""

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from beatlist import read


def run():
    t = read("shadow1438.csv")
    fig, ax = plt.subplots(figsize=(9, 4.9))
    labels = []
    values = []
    for h, b, m, c in [
        ("Nominal sky", "MIT_slope", "nominal", "#146D76"),
        ("Broader wings", "MIT_slope", "wings", "#146D76"),
        ("Linear sky", "MIT_slope", "linear", "#146D76"),
        ("MIT calibration", "MIT_slope", "nominal", "#B74B2C"),
        ("SVO calibration", "SVO_slope", "nominal", "#B74B2C"),
        ("Gaia red proxy", "Gaia_RP_proxy", "nominal", "#B74B2C"),
    ]:
        (a,) = [
            a
            for a in t
            if (a["flux"], a["source"], a["band"], a["psf"])
            == ("corrected", b, "both", m)
        ]
        code = "obs" if len(labels) < 3 else "expected"
        y = 6 - len(labels) - 0.55 * (len(labels) >= 3)
        v, l, r = [100 * float(a[code + q]) for q in ("", "_lo", "_hi")]
        ax.plot([l, r], [y, y], linewidth=2.2, color=c)
        ax.scatter([v], [y], color=c, s=63, zorder=4, edgecolor="white", linewidth=1.1)
        ax.text(r + 1, y, f"{v:.1f}%", va="center", color=c, fontsize=11, weight="bold")
        labels.append(h)
        values.append(y)
    ax.axhline(3.225, color="#CCD2D5", lw=1)
    ax.axvline(0, color="#7F8C92", lw=0.8, ls="--", zorder=-1)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#DFE4E7")
    ax.set_yticks(values, labels)
    ax.set_xlim(-15, 55)
    ax.set_ylim(-0.35, 6.8)
    ax.xaxis.set_major_formatter(PercentFormatter(100, 0))
    ax.tick_params(length=0, pad=7, labelsize=11)
    ax.set_xlabel("Fraction of the faint star’s light lost", labelpad=10, fontsize=11)
    ax.spines[:].set_visible(False)
    fig.subplots_adjust(top=0.78, left=0.235, bottom=0.24, right=0.975)
    fig.text(
        0.036,
        0.92,
        "Could a nearby star explain the TOI-1438 signal?",
        weight="bold",
        size=17,
        color="#112735",
    )
    fig.text(
        0.036, 0.838, "Palomar measurements", weight="bold", size=11, color="#146D76"
    )
    fig.text(0.291, 0.838, "vs.", size=11, color="#465964")
    fig.text(
        0.325,
        0.838,
        "an eclipse with equal fractional depth across filters",
        weight="bold",
        size=11,
        color="#B74B2C",
    )
    fig.text(
        0.036,
        0.043,
        "20 exposure pairs across 19 test dates   •   Lines show central 95% of resamples within each model.",
        color="#465964",
        size=10,
    )
    fig.savefig("shadow1438.png", dpi=170)


if __name__ == "__main__":
    run()
