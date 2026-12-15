"""Show two pairs of eclipses, with the clock fitted to only the deeper eclipse."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt
from collections import defaultdict


def check():
    catalog = {r["entry"]: r for r in read("backbinary.csv")}
    assert len(catalog) == 10
    sec = {q["entry"] for q in read("binaryfits.csv") if q["group"] == "secondary"}
    f = read("binarytimes.csv")
    cases = [v for v in read("binarydepth.csv") if v["entry"] in sec]
    for tag, L in [
        ("listed", [q for q in cases if q["kind"] == "listed"]),
        ("shared", [q for q in cases if q["kind"] == "shared"]),
        ("refined", [q for q in f if q["entry"] in sec]),
    ]:
        print(
            tag, sum(min(float(r["corrected"]), float(r["raw"])) > 0 for r in L), len(L)
        )
    for k in sorted({r["epic"] for r in f}):
        l = [r for r in f if r["epic"] == k]
        assert len({r["p"] for r in l}) == 1
        a = [r for r in l if r["entry"] not in sec]
        b = [r for r in l if r["entry"] in sec]
        for u in a:
            for v in b:
                assert abs(float(u["center"]) - float(v["center"])) > 1.65 * (
                    float(u["duration"]) + float(v["duration"])
                )
        v = next(
            r
            for r in read("backbinaryhits.csv")
            if r["epic"] == k and r["rank"] == "1" and r["sign"] == "1"
        )
        print(
            k,
            "overlap",
            v["hits"],
            v["shared_hits"],
            v["fitted_hits"],
            "of",
            v["n"],
            "fraction",
            round(float(v["fitted_frac"]), 4),
        )
    for s in ("1", "-1"):
        print(
            s,
            "at least half",
            sum(
                v["sign"] == s
                and float(v["fitted_frac"]) >= 0.5
                and int(v["fitted_hits"]) >= 3
                and int(v["fitted_sectors"]) >= 2
                for v in read("backbinaryhits.csv")
            ),
        )


def plot():
    data = read("binaryshape.csv")
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a9bcc4",
            "xtick.color": "#456476",
            "ytick.color": "#456476",
            "text.color": "#123749",
            "axes.labelcolor": "#19485d",
        }
    )
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.5))
    fig.subplots_adjust(
        left=0.143, right=0.966, bottom=0.16, top=0.716, wspace=0.27, hspace=0.51
    )
    fig.text(
        0.05, 0.92, "One orbital period predicts both eclipses", weight="bold", size=19
    )
    fig.text(
        0.05,
        0.86,
        "Two-minute TESS photometry   /   Period fitted on the left and applied unchanged on the right",
        size=12,
        color="#436679",
    )
    for j, label in enumerate(
        ["Deeper eclipse in the catalog", "Predicted companion eclipse"]
    ):
        axs[0, j].set_title(label, loc="left", fontweight="bold", size=12, pad=26)
    for i, k in enumerate(["210958990", "220598367"]):
        fit = next(v for v in read("binaryfits.csv") if v["epic"] == k)
        for j, label in enumerate(["primary", "secondary"]):
            ax = axs[i, j]
            rows = [v for v in data if v["epic"] == k and v["kind"] == label]
            ax.axhline(0, color="#a1b3bc", lw=0.8)
            for field, col, m in [
                ("raw", "#cc601e", "^"),
                ("corrected", "#016f72", "o"),
            ]:
                bins = defaultdict(list)
                for v in rows:
                    bins[float(v["minutes"])].append(float(v[field]) / 1e3)
                t = sorted(bins)
                ax.errorbar(
                    np.array(t) / 60,
                    [np.mean(bins[h]) for h in t],
                    yerr=[np.std(bins[h], ddof=1) / np.sqrt(len(bins[h])) for h in t],
                    lw=1.15,
                    marker=m,
                    ms=3.7,
                    alpha=0.94,
                    color=col,
                    elinewidth=0.9,
                    label=field.capitalize(),
                )
            ax.set_xlim(-3.72, 3.72)
            ax.text(
                0.0,
                1.04,
                "EPIC " + k if j == 0 else f"{float(fit['period']):.6f} days",
                transform=ax.transAxes,
                va="bottom",
                size=10,
                bbox=dict(fc="white", ec="none", pad=1, alpha=0.91),
            )
            if not j:
                ax.set_ylabel("Flux change (‰)")
    axs[0, 0].legend(frameon=False, fontsize=9, loc="lower left")
    fig.text(0.55, 0.078, "Hours from predicted eclipse center", size=11, ha="center")
    fig.text(
        0.05,
        0.024,
        "Each point averages local brightness measurements across events. Bars show standard errors across events. Scale varies by panel.",
        color="#456476",
        size=9.5,
    )
    fig.savefig("binaryshape.png", dpi=140)
    plt.close()


if __name__ == "__main__":
    check()
    plot()
