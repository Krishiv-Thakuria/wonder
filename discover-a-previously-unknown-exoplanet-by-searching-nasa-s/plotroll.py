"""Recalculate the early control and plot the selected dips and time offsets."""

import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator


def read(name):
    with Path(__file__).with_name(name + ".csv").open() as f:
        return list(csv.DictReader(f))


def main():
    data = read("roll31")
    meta = read("roll31meta")
    controls = read("roll31offsets")
    assert len(data) == 62 and len(meta) == 67
    assert {r["epic"] for r in data} == {r["epic"] for r in read("twohosts")[:31]}
    for v in data:
        cycle = 12 * np.median(
            [float(r["cadence_days"]) for r in meta if r["epic"] == v["epic"]]
        )
        ratio = float(v["period"]) / cycle
        assert (abs(ratio / round(ratio) - 1) < 0.002) == bool(int(v["near"]))
        offsets = [
            r for r in controls if r["epic"] == v["epic"] and r["sign"] == v["sign"]
        ]
        assert len(offsets) == 2 * round(ratio) and float(offsets[0]["score"]) == float(
            v["score"]
        )
        np.testing.assert_allclose(
            np.median([float(r["score"]) for r in offsets[2::2]]),
            float(v["whole_median"]),
        )
    for s in ("1", "-1"):
        a = [r for r in data if r["sign"] == s]
        print(
            s,
            len(a),
            sum(int(r["near"]) for r in a),
            sum(float(r["score"]) >= 8 for r in a),
        )
        assert all(r["near"] == "1" for r in a if float(r["score"]) >= 8)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "text.color": "#192c3a",
            "axes.labelcolor": "#425569",
            "axes.edgecolor": "#d5dee4",
            "xtick.color": "#425569",
            "ytick.color": "#425569",
        }
    )
    fig, (ax, b) = plt.subplots(
        1, 2, figsize=(11.6, 5.2), gridspec_kw=dict(width_ratios=[1.08, 1])
    )
    fig.subplots_adjust(left=0.083, right=0.973, bottom=0.205, top=0.72, wspace=0.29)
    fig.text(
        0.046,
        0.9,
        "The strongest K2 dip follows the spacecraft’s rhythm",
        fontsize=19,
        fontweight="bold",
    )
    fig.text(
        0.047,
        0.826,
        "The telescope corrected its pointing about every 12 exposures. A single transit every 48 exposures would leave three quiet gaps.",
        fontsize=10,
        color="#415469",
    )
    for axis in (ax, b):
        axis.grid(axis="y", color="#e4eaef")
        axis.set_axisbelow(True)
    for s, label, col, marker in [
        ("1", "Dips", "#087f7f", "o"),
        ("-1", "Brightenings", "#c74d29", "^"),
    ]:
        subset = [r for r in data if r["sign"] == s]
        ax.scatter(
            [float(r["period"]) for r in subset],
            [float(r["score"]) for r in subset],
            marker=marker,
            s=50,
            color=col,
            alpha=0.82,
            lw=0.7,
            edgecolors="white",
            zorder=3,
            label=label,
        )
    ax.set_xscale("log")
    for n in range(4, 11):
        ax.axvline(
            n * 0.24520323, lw=0.95, alpha=0.86, color="#a1adbb", ls="--", zorder=1
        )
    ax.set_xlim(0.8, 25)
    ax.set_ylim(4.6, 15.3)
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 4, 8, 16]))
    ax.set_xticklabels(["1", "2", "4", "8", "16"])
    ax.minorticks_off()
    ax.set_ylabel("Search score")
    ax.set_xlabel("Period in days  ·  logarithmic scale", labelpad=7)
    ax.set_title("Top signals in 31 fields", loc="left", pad=12)
    ax.legend(frameon=False, loc="upper right")
    a = [r for r in controls if r["epic"] == "211424769" and r["sign"] == "1"]
    y = np.array([float(v["score"]) for v in a])
    assert len(y) == 8 and np.all(y[::2] > 0) and np.all(y[1::2] < 0)
    x = np.arange(8) * 6
    b.bar(x, y, width=4, color=["#087f7f" if v > 0 else "#c74d29" for v in y])
    for i, v in zip(x, y):
        b.text(
            i,
            v + (0.55 if v > 0 else -0.55),
            f"{v:.1f}",
            ha="center",
            va="bottom" if v > 0 else "top",
            fontsize=9,
        )
    b.axhline(0, color="#7c929d", lw=0.8)
    b.set_xticks(x)
    b.set_yticks([-10, -5, 0, 5, 10, 15])
    b.set_ylim(-11.5, 16.5)
    b.set_ylabel("Signed dip score")
    b.set_xlabel("Offset from the predicted dip in exposures", labelpad=7)
    b.set_title("EPIC 211424769  ·  0.981 days", loc="left", pad=12)
    fig.text(
        0.044,
        0.042,
        "Dashed lines mark selected multiples of 12 exposures. Each score combines many windows. These are diagnostics, not planet probabilities.",
        fontsize=9,
        color="#546877",
    )
    fig.savefig("k2roll.png", dpi=165)


if __name__ == "__main__":
    main()
