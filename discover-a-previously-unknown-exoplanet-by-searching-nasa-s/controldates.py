"""Plot held-out changes for every control in which timing modulation won."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt
from collections import defaultdict


def plot():
    a = read("beatdiagnose.csv")
    b = read("beatctrl_test.csv")
    assert len(b) == len({r["sha"] for r in b}) == 188
    assert all(int(r["q"]) % 3 == 1 for r in b)
    print("test samples", sum(int(v["n"]) for v in b))
    known = {(r["kic"], int(r["q"])) for r in b}
    for r in read("beatdiagnosewindows.csv"):
        assert (r["kic"], int(r["q"])) in known
    systems = defaultdict(dict)
    for v in a:
        systems[v["kic"]][v["model"]] = v
    assert len(systems) == 32
    clips = [v for v in read("beatadaptive.csv") if float(v["mode"]) != 0]
    rows = []
    for s in clips:
        d = systems[s["kic"]]
        t, u = d["fixed"], d["training"]
        rows.append((u["label"], float(t["weak"]), float(u["weak"])))
    rows.sort(key=lambda r: r[1] - r[2])
    print("unchanged", 32 - len(rows))
    for k, d in systems.items():
        if k not in {v["kic"] for v in clips}:
            assert np.isclose(float(d["fixed"]["weak"]), float(d["training"]["weak"]))
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a9bcc4",
            "xtick.color": "#34596e",
            "ytick.color": "#244358",
            "text.color": "#123749",
            "axes.labelcolor": "#19485d",
        }
    )
    fig, ax = plt.subplots(figsize=(10.5, 5.7))
    fig.subplots_adjust(left=0.211, right=0.914, top=0.75, bottom=0.215)
    fig.text(
        0.042,
        0.9,
        "Allowing transit times to shift helps four planets and hurts two",
        weight="bold",
        size=16,
    )
    fig.text(
        0.042,
        0.826,
        "Withheld Kepler observations   /   26 other known companions had identical predictions",
        size=12,
        color="#456476",
    )
    ax.axvline(3.5, color="#b07944", lw=1, ls=":")
    ax.grid(axis="x", alpha=0.18)
    for i, (label, x, y) in enumerate(rows):
        c = "#007169" if y > x else "#bc531b"
        ax.plot([x, y], [i, i], c=c, lw=2.4, zorder=2)
        ax.scatter(
            [x],
            [i],
            s=72,
            facecolors="white",
            edgecolors="#405c78",
            linewidth=1.65,
            zorder=3,
        )
        ax.scatter([y], [i], s=73, color=c, zorder=3)
        ax.text(16.1, i, f"{y - x:+.2f}", va="center", color=c, fontweight="bold")
    ax.set(
        yticks=np.arange(len(rows)),
        yticklabels=[v[0] for v in rows],
        xlabel="Weaker of the raw and corrected scores",
        xlim=(0, 17.8),
        ylim=(5.6, -0.6),
        xticks=np.arange(0, 17, 2),
    )
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=10)
    fig.text(
        0.042,
        0.065,
        "Hollow circles assume a constant period. Filled circles allow timing shifts. The dotted line marks the minimum score of 3.5.",
        size=10,
        color="#456476",
    )
    fig.savefig("controldates.png", dpi=138)
    plt.close()


if __name__ == "__main__":
    plot()
