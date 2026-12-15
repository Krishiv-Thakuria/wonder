"""Show actual K2-371 b measurements alongside the quality-flag sensitivity of known controls."""

from recoverever import read, write, base, fetch, np, outlier
from pathlib import Path
import sys
import matplotlib.pyplot as plt


def sample(folder):
    r = next(v for v in read(folder / "backprecise.csv") if v["epic"] == "211399359")
    (t, y, bits), _ = fetch(r["epic"], 5)
    p, e = float(r["p1"]), float(r["e1"])
    out = []
    for n in np.unique(np.rint((t[np.isfinite(t)] - e) / p)):
        x = (t - e - p * n) * 24
        keep = (
            (abs(x) <= 6)
            & np.isfinite(y).all(axis=1)
            & ((bits == 0) | (bits == outlier))
        )
        left = keep & (x < -2)
        right = keep & (x > 2)
        if min(left.sum(), right.sum()) < 3:
            continue
        a, b = [np.median(x[q]) for q in (left, right)]
        u, v = [np.median(y[q, 0]) for q in (left, right)]
        level = u + (v - u) * (x - a) / (b - a)
        for i in np.where(keep & (abs(x) <= 4))[0]:
            out.append(
                dict(
                    cycle=int(n),
                    btjd=t[i],
                    hours=x[i],
                    quality=bits[i],
                    relative_percent=(y[i, 0] / level[i] - 1) * 100,
                )
            )
    write("ever371.csv", out)
    return out


def plot(rows, tests):
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.5, 5.6), gridspec_kw={"width_ratios": [1.6, 1]}
    )
    fig.subplots_adjust(left=0.092, right=0.974, top=0.70, bottom=0.22, wspace=0.42)
    ink = "#122f43"
    teal = "#007a7c"
    amber = "#c5571f"
    sub = "#576e82"
    grey = "#dee7ec"
    fig.text(
        0.042,
        0.898,
        "When a transit looks like an outlier",
        fontsize=21,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.043,
        0.826,
        "Known planet K2-371 b    /    Predictions from TESS    /    Measurements from K2 campaign 5",
        fontsize=11,
        color=sub,
    )
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, labelcolor=ink, labelsize=9.5)
    a.yaxis.grid(color=grey)
    a.axvline(0, color="#a9bacc", ls="--", lw=1)
    a.axhline(0, color="#a9bacc", lw=1)
    for flag, color, title in [
        (0, teal, "Unflagged"),
        (outlier, amber, "Only outlier flag"),
    ]:
        v = [s for s in rows if int(s["quality"]) == flag]
        print(title, len(v), sum(abs(float(s["hours"])) < 1 for s in v))
        a.scatter(
            [float(s["hours"]) for s in v],
            [float(s["relative_percent"]) for s in v],
            s=13,
            alpha=0.74,
            c=color,
            label=title,
            edgecolor="none",
        )
    a.set_xlabel("Hours from predicted transit center", color=ink, labelpad=7)
    a.set_ylabel("Brightness change (%)", color=ink, labelpad=6)
    a.set_xlim(-4.05, 4.05)
    a.set_title(
        "K2 measurements aligned by predicted time",
        color=ink,
        pad=10,
        loc="left",
        fontsize=11,
        weight="bold",
    )
    a.legend(
        frameon=False,
        fontsize=9.5,
        loc="lower left",
        handlelength=0.8,
        markerscale=1.45,
    )
    stars = [
        q
        for q in tests
        if q["matched"] == "1" and q["version"] == "fit" and q["flags"] == "plus"
    ]
    stars.sort(key=lambda r: -int(r["n"]))
    pos = np.arange(len(stars))[::-1]
    for i, r in zip(pos, stars):
        clean = next(
            s
            for s in tests
            if s["star"] == r["star"]
            and s["version"] == "fit"
            and s["flags"] == "clean"
        )
        left, right = int(clean["n"]), int(r["n"])
        b.barh(i, right, color=amber, height=0.57)
        b.barh(i, left, color=teal, height=0.57)
        b.text(right + 0.32, i, f"{left} → {right}", color=ink, va="center", fontsize=9)
    b.set_yticks(pos, [v["star"] for v in stars])
    b.set_xticks([0, 5, 10, 15])
    b.set_xlim(0, 19.1)
    b.xaxis.grid(color=grey)
    b.set_xlabel(
        "With clean data  →  with outliers included",
        color=ink,
        labelpad=7,
        fontsize=9.4,
    )
    b.set_title(
        "Usable transit windows",
        loc="left",
        color=ink,
        pad=10,
        fontsize=11,
        weight="bold",
    )
    fig.text(
        0.044,
        0.063,
        "Each dot is one EVEREST exposure. The bars show eight known planets recovered in TESS. More usable windows alone cannot establish a discovery.",
        fontsize=9.2,
        color=sub,
    )
    fig.savefig("ever371.png", dpi=172)
    if "--local" in sys.argv:
        fig.savefig("everpreview.png", dpi=88)


if __name__ == "__main__":
    folder = Path() if "--local" in sys.argv else base
    rows = read(folder / "ever371.csv") if "--offline" in sys.argv else sample(folder)
    plot(rows, read(folder / "backexample.csv"))
