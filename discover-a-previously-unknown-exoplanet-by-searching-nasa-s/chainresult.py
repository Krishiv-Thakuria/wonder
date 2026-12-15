"""How did the locked gap forecasts perform? Compare signs within each field."""

from beatlist import read
import numpy as np
from collections import defaultdict
import matplotlib.pyplot as plt


def run():
    data = read("chaintest.csv")
    wings = read("chainwings.csv")

    def key(r):
        return tuple(r[k] for k in ("kic", "slot", "band", "sign", "period"))

    assert list(map(key, data)) == list(map(key, wings))
    pairs = defaultdict(dict)
    for r, s in zip(data, wings):
        assert 0 <= int(s["usable"]) <= int(r["held_n"])
        if int(r["held_n"]) >= 3:
            pairs[key(r)[:3]][r["sign"]] = float(r["held_score"])
    print("later measurements with outer wings", sum(int(w["usable"]) for w in wings))
    grouped = defaultdict(list)
    for (k, _, _), s in pairs.items():
        if len(s) == 2:
            grouped[k].append(s["1"] - s["-1"])
    delta = np.array([np.mean(z) for z in grouped.values()])
    print(
        "contrasts",
        sum(map(len, grouped.values())),
        "stars",
        len(delta),
        "positive",
        sum(delta > 0),
        "mean",
        delta.mean(),
        "SE across stars",
        delta.std(ddof=1) / np.sqrt(len(delta)),
    )
    fig, (ax, ay) = plt.subplots(1, 2, figsize=(10, 5.2), sharey=True)
    fig.subplots_adjust(left=0.091, right=0.973, top=0.77, bottom=0.2, wspace=0.09)
    ink = "#203445"
    fig.text(
        0.09,
        0.905,
        "Do the predicted dips repeat?",
        color=ink,
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.09,
        0.84,
        "Kepler systems with gaps between known orbits   /   312 forecasts in 50 fields",
        fontsize=12,
        color="#3b5268",
    )
    for sign, a, name, col in [
        ("1", ax, "Dimming", "#03766a"),
        ("-1", ay, "Brightening", "#b35723"),
    ]:
        z = [r for r in data if r["sign"] == sign]
        for attr in ("score", "held_score"):
            best = max(z, key=lambda r: float(r[attr]))
            print(
                name,
                attr,
                best["kic"],
                best["period"],
                best["score"],
                best["held_score"],
                best["all_ge"],
            )
        print("usable", sum(int(r["held_n"]) >= 3 for r in z))
        for band, m in [("narrow", "o"), ("wide", "^")]:
            val = np.array(
                [
                    [float(r[k]) for k in ("score", "held_score")]
                    for r in z
                    if r["band"] == band and int(r["held_n"]) >= 3
                ]
            )
            a.scatter(
                *val.T, c=col, s=23, alpha=0.64, edgecolors="none", marker=m, label=band
            )
        a.set(
            xlim=(2.1, 6.18),
            ylim=(-4.6, 4.7),
            xlabel="Training score",
            xticks=[2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6],
        )
        a.axhline(0, lw=0.75, c=ink)
        a.axhline(3.5, lw=1.0, c=ink, ls="--")
        a.text(2.27, 3.86, name, weight="bold", color=col, fontsize=12)
        a.spines[:].set_visible(False)
        a.set_facecolor("#f6f8f9")
        a.tick_params(color="white", labelcolor=ink)
        a.legend(loc="lower left", frameon=False, ncol=2, fontsize=9)
    ax.set_ylabel("Score on reserved dates")
    fig.text(
        0.09,
        0.051,
        "Each point has at least three usable test windows. No prediction reaches the dashed threshold of 3.5.",
        color="#3b5268",
        fontsize=10,
    )
    fig.savefig("chainresult.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
