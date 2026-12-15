"""Scores for the leading forecasts and predictability of apparent transit times."""

from beatlist import read
import matplotlib.pyplot as plt
import numpy as np


def plot():
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 4.65))
    rows = [r for r in read("beattest.csv") if int(r["rank"]) == 1]
    colors = ["#D86226", "#5A7889", "#087758"]
    for i, (ctrl, sign, name) in enumerate(
        [
            ("0", "1", "Search dips"),
            ("0", "-1", "Search rises"),
            ("1", "1", "Known companions"),
        ]
    ):
        g = [r for r in rows if r["control"] == ctrl and r["sign"] == sign]
        a.scatter(
            [float(v["score"]) for v in g],
            [float(v["weak"]) for v in g],
            label=name,
            s=27,
            alpha=0.8,
            linewidths=0.4,
            edgecolor="white",
            color=colors[i],
        )
    a.axhline(3.5, color="#404050", ls=":", lw=1)
    a.set(xlabel="Score where the period was chosen", ylabel="Score on reserved dates")
    a.set_title("First choice on each Kepler field", loc="left", pad=14, weight="bold")
    a.legend(frameon=False, fontsize=8.8, loc="upper left")
    s = read("clocktest.csv")
    x = 100 * np.array([float(v["train_both"]) for v in s])
    y = 100 * np.array([min(float(v["slope_gain"]), float(v["raw_gain"])) for v in s])
    b.axvline(0, c="#404050", lw=0.8)
    b.axhline(0, c="#404050", lw=0.8)
    for cond, c in [(x <= 0, colors[1]), (x > 0, colors[0])]:
        b.scatter(x[cond], y[cond], s=26, color=c, alpha=0.86)
    b.set(xlabel="Training error reduction (%)", ylabel="Reserved error reduction (%)")
    b.set_title(
        "Can the local slope predict timing?", loc="left", pad=14, weight="bold"
    )
    for ax, point in [
        (
            a,
            [
                (float(r["score"]), float(r["weak"]))
                for r in rows
                if r["kic"] == "5475431" and r["sign"] == "1"
            ][0],
        ),
        (b, (x[x.argmax()], y[x.argmax()])),
    ]:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.16)
        ax.set_axisbelow(True)
        ax.annotate(
            "KOI-1546",
            point,
            (-8, -12) if ax is b else (47, -20),
            arrowprops=None
            if ax is b
            else dict(arrowstyle="-", color="#9c573a", linewidth=0.7),
            textcoords="offset points",
            ha="right" if ax is b else "left",
            fontsize=9,
        )
    fig.tight_layout(pad=1.5)
    fig.savefig("heldbeats.png", dpi=155)


if __name__ == "__main__":
    plot()
