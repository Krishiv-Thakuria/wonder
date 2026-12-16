"""Plot the timing profiles without fitting the photometry again."""

import matplotlib.pyplot as plt
import numpy as np
import csv
from pathlib import Path


def read(name):
    path = Path(name)
    if not path.exists():
        path = Path(__file__).with_name(name)
    return list(csv.DictReader(path.open()))


def run():
    q = read("cmoffset_curve.csv")
    data = read("cmoffset.csv")
    highlights = []
    for r in data:
        if r["basis"] == "joint":
            assert float(r["first"]) > 0 and float(r["last"]) > 0
            highlights.append(int(r["offset"]))
    assert sorted(highlights) == [44, 44, 44, 45]
    x, a, b, d, f = np.array([[float(v) for v in z.values()] for z in q]).T
    assert tuple(x[v.argmax()] for v in (a, b, d + f)) == (-6, 23, 44)
    ink = "#142e46"
    ocean = "#006e74"
    rust = "#bb490c"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.labelcolor": ink,
        }
    )
    fig = plt.figure(figsize=(11.1, 6.4), facecolor="#faf9f5")
    fig.text(
        0.055, 0.908, "What if the object arrived later?", fontsize=22, weight="bold"
    )
    fig.text(
        0.055,
        0.854,
        "Only the object’s timing changes. The two stars stay on their measured orbits.",
        fontsize=12,
    )
    boxes = fig.add_gridspec(
        1, 3, left=0.085, right=0.966, bottom=0.245, top=0.71, wspace=0.17
    )
    for j, v in enumerate([a, b, d + f]):
        ax = fig.add_subplot(boxes[0, j])
        ax.set_facecolor("none")
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_xlim(-120, 120)
        ax.set_xticks([-120, -60, 0, 60, 120])
        ax.set_ylim(-165, 90)
        ax.set_yticks([-150, -100, -50, 0, 50])
        ax.grid(axis="y", color="#dae2e3", lw=0.85)
        ax.axhline(0, color="#648098", lw=1.0)
        ax.axvline(0, color="#8599a3", ls=":", lw=1.3)
        if not j:
            ax.set_ylabel("Fit gain over a local line")
        else:
            ax.tick_params(labelleft=False)
        if j == 1:
            ax.set_xlabel("Delay of the proposed object (minutes)", labelpad=10)
        ax.tick_params(length=0, pad=6)
        ax.plot(x, v, color=ocean, lw=2.1)
        k = v.argmax()
        ax.scatter(x[k], v[k], s=48, color=rust, zorder=5)
        ax.text(
            x[k],
            v[k] + 10,
            f"{int(x[k]):+} min",
            color=rust,
            ha="center",
            weight="bold",
        )
        ax.set_title(
            "Sector " + str(24 + j),
            loc="left",
            pad=11,
            color=ink,
            fontsize=13,
            weight="bold",
        )
        if j == 2:
            ax.scatter(0, v[120], s=34, facecolor="white", edgecolor=ink, zorder=4)
            ax.text(6, v[120] - 14, "Original", size=9, color=ink)
    fig.text(
        0.055,
        0.09,
        "The last panel combines both windows. A shared delay improves the fit, but the orbit does not predict it.",
        fontsize=11,
        weight="bold",
    )
    fig.text(
        0.055,
        0.045,
        "CM Draconis   /   NASA TESS   /   Aperture flux adjusted with neighboring binary cycles. Retrospective fits.",
        fontsize=9,
        color="#526a7b",
    )
    fig.savefig("cmoffset.png", dpi=145)
    print("Shared best delays", highlights, "minutes")
    print(
        "Full gain ranges",
        [(round(v.min(), 2), round(v.max(), 2)) for v in [a, b, d + f]],
    )


if __name__ == "__main__":
    run()
