"""Recheck the catalog predictions, absence of previous targets and hidden examples."""

from beatlist import read
from collections import defaultdict, Counter
from pathlib import Path
import hashlib
import numpy as np
import matplotlib.pyplot as plt


def eq(a, m, b, j, k):
    j, k = int(j), int(k)
    assert a < m < b and j in range(2, 6) and k in range(2, 6)
    assert abs((j - 1) / a + k / b - (j + k - 1) / m) < 1e-12
    assert max(abs(m / a * (j - 1) / j - 1), abs(b / m * (k - 1) / k - 1)) <= 0.04


def verify():
    sample = read("chainpred.csv")
    stars = {v["kic"]: v for v in read("chainstars.csv")}
    old = read(Path(__file__).parent / "beatstars.csv")
    assert not set(stars) & {v["kic"] for v in old}
    by = defaultdict(dict)
    for r in read("chainmasks.csv"):
        by[r["kic"]][r["koi"]] = float(r["p"])
    assert Counter(r["kic"] for r in sample) == {
        k: int(v["guesses"]) for k, v in stars.items()
    }
    for v in sample:
        z = by[v["kic"]]
        a, b, c, m, t = map(
            float, [v["pleft"], v["pright"], v["pthird"], v["pred"], v["alt"]]
        )
        assert [a, b, c] == [z[v[key]] for key in ["left", "right", "third"]]
        assert 1.2 <= m <= 65 and abs(t / m - 1) <= 0.01
        assert not any(abs(p / m - 1) < 0.011 for p in z.values())
        eq(a, m, b, v["j"], v["k"])
        if v["side"] == "left":
            eq(c, a, t, v["other"], v["j"])
        else:
            assert v["side"] == "right"
            eq(t, b, c, v["k"], v["other"])
    print(len(sample), "predictions on", len(stars), "fields")
    print("SHA-256", hashlib.sha256(Path("chainpred.csv").read_bytes()).hexdigest())
    tests = read("chainhidden.csv")
    for v in tests:
        a, b, m = map(float, [v["a"], v["b"], v["pred"]])
        eq(*sorted([a, m, b]), v["j"], v["k"])
    for slot in ("middle", "inner", "outer"):
        s = [r for r in tests if r["slot"] == slot]
        print(
            slot,
            len(s),
            [sum(abs(float(v["delta"])) <= x for v in s) for x in (1e-4, 0.001, 0.01)],
        )
    rows = [v for v in read("chaintestpairs.csv") if float(v["err"]) <= 0.01]
    for r in rows:
        assert abs(float(r["pred"]) / float(r["true"]) - 1 - float(r["delta"])) < 1e-10
    print("pairs", len(rows), "hidden", len({v["hidden"] for v in rows}))
    return rows


def plot(rows):
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a9bcc4",
            "xtick.color": "#456476",
            "ytick.color": "#456476",
            "text.color": "#123749",
            "axes.labelcolor": "#19485d",
        }
    )
    fig, a = plt.subplots(figsize=(10, 5.8))
    fig.subplots_adjust(left=0.113, right=0.95, bottom=0.22, top=0.78)
    fig.text(
        0.05,
        0.91,
        "Two matching predictions can still miss the planet",
        weight="bold",
        size=18,
    )
    fig.text(
        0.05,
        0.843,
        "Hide each middle object in turn   /   28 estimates for 20 catalog periods",
        size=12,
        color="#3c6174",
    )
    for i in (1, 2):
        p = [v for v in rows if (int(v["order"]) == 1) == (i == 1)]
        a.scatter(
            [abs(float(r["err"])) * 100 for r in p],
            [abs(float(r["delta"])) * 100 for r in p],
            c=["#126c81", "#ba541a"][i - 1],
            s=62,
            edgecolors="white",
            lw=0.7,
            marker=["o", "D"][i - 1],
            label=["Closest agreement", "Alternative"][i - 1],
            zorder=3,
        )
    a.set(
        xscale="log",
        yscale="log",
        xlim=(0.00042, 2),
        ylim=(0.0003, 44),
        xlabel="Difference between predictions (%)",
        ylabel="Error in the predicted period (%)",
    )
    a.axhspan(0.0003, 0.1, facecolor="#e2f4ed")
    a.axhline(0.1, color="#358068", lw=1, linestyle="--")
    a.text(
        0.021,
        0.0007,
        "All five points below 0.1% come\nfrom Kepler-80 and Kepler-223.",
        size=10,
        color="#11644d",
    )
    a.grid(alpha=0.13)
    a.legend(
        loc="center left",
        bbox_to_anchor=(0.012, 0.51),
        facecolor="white",
        framealpha=1,
        edgecolor="#d4e5e8",
        fontsize=10,
    )
    for axis in (a.xaxis, a.yaxis):
        axis.set_major_formatter(plt.FuncFormatter(lambda x, p: f"{x:g}"))
    fig.text(
        0.05,
        0.046,
        "The two estimates use different pairs of neighbors. They share one planet and assume small integer period ratios.",
        color="#456476",
        size=10,
    )
    fig.savefig("chainpairs.png", dpi=145)
    plt.close()


if __name__ == "__main__":
    plot(verify())
