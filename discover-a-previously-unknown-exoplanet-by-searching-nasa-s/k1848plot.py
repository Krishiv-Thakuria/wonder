"""Side-by-side folded light and spatial response tests for KIC 9177629."""

from k1848 import np, source, d, D, write
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path


def bins():
    curves = source("k1848shape.csv")
    records = []
    for name in ["forecast", "known"]:
        rows = [v for v in curves if v["kind"] == name]
        t, z = np.array([[float(v[x]) for x in ("hour", "raw")] for v in rows]).T
        for h in np.arange(-3.0, 3.01, 0.5):
            y = -z[abs(t - h) <= 0.25]
            records.append(
                dict(
                    kind=name,
                    hour=h,
                    n=len(y),
                    avg=y.mean(),
                    se=y.std(ddof=1) / np.sqrt(len(y)),
                )
            )
    write("k1848bin.csv", records)
    return records


def plot():
    curves = bins() if Path("k1848shape.csv").exists() else source("k1848bin.csv")
    maps = source("k1848grid.csv")
    paper = "#f8f9f8"
    ink = "#153341"
    blue = "#12628d"
    muted = "#4d6876"
    cmap = LinearSegmentedColormap.from_list(
        "spatial", ["#102c45", "#12668b", "#5bb6ba", "#f0d784", "#fff4dd"]
    )
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "xtick.color": muted,
            "ytick.color": muted,
            "font.family": "DejaVu Sans",
            "axes.labelcolor": ink,
        }
    )
    fig = plt.figure(figsize=(12, 7.6), facecolor=paper)
    fig.text(
        0.06,
        0.94,
        "KEPLER-1848     /     KIC 9177629",
        color=blue,
        weight="bold",
        fontsize=10,
    )
    fig.text(
        0.06, 0.878, "A weak dip near a known planet host", fontsize=23, weight="bold"
    )
    fig.text(
        0.06,
        0.832,
        "Timing and width fixed before the comparison. The 2.48-day signal fell short of the survey threshold.",
        color=muted,
        fontsize=11,
    )
    fig.text(
        0.103, 0.773, "Aperture brightness change   ·   ppm", fontsize=12, weight="bold"
    )
    fig.text(0.681, 0.773, "Source fit   ·   arcseconds", fontsize=12, weight="bold")
    for j, (label, title, dur, ylim) in enumerate(
        [
            ("forecast", "2.48 days    /    unverified", d, (-68, 44)),
            ("known", "5.60 days    /    known planet b", D, (-269, 85)),
        ]
    ):
        y0 = 0.488 - 0.329 * j
        a = fig.add_axes([0.103, y0, 0.493, 0.258], facecolor=paper)
        b = fig.add_axes([0.67, y0, 0.207, 0.258])
        v = [r for r in curves if r["kind"] == label]
        h, y, err = np.array(
            [[float(r[k]) for k in ["hour", "avg", "se"]] for r in v]
        ).T
        a.spines[:].set_visible(False)
        a.axvspan(-12 * dur, 12 * dur, color="#d8e8ed", zorder=-3)
        a.axhline(0, lw=0.9, color=muted, zorder=-1)
        a.grid(axis="y", color="#e0e5e6", linewidth=0.55)
        a.errorbar(h, y, err, color=blue, fmt="o", ms=5, elinewidth=1.15, capsize=2.6)
        a.set(xlim=(-3.26, 3.26), ylim=ylim)
        a.text(0.024, 0.055, title, transform=a.transAxes, fontsize=10.5, weight="bold")
        a.tick_params(length=0, pad=7)
        if j:
            a.set_xlabel("Hours from the predicted center", labelpad=6)
        g = np.array(
            [
                float(r["z"])
                for r in maps
                if r["kind"] == label and r["source"] == "grid" and r["fit"] == "point"
            ]
        ).reshape(41, 41)
        b.imshow(
            g,
            origin="lower",
            extent=[-4.1, 4.1, -4.1, 4.1],
            vmin=0,
            vmax=g.max(),
            cmap=cmap,
            interpolation="bilinear",
        )
        y, x = np.unravel_index(g.argmax(), g.shape)
        b.plot(0.2 * x - 4, 0.2 * y - 4, "o", mfc="none", mec=ink, ms=11, mew=1.4)
        b.plot(0, 0, "+", color="#aa3913", ms=14, mew=2)
        b.set(xticks=[-4, 0, 4], yticks=[-4, 0, 4], ylabel="North")
        if j:
            b.set_xlabel("East")
        b.tick_params(length=0, pad=4)
        b.spines[:].set_visible(False)
    fig.text(
        0.06,
        0.055,
        "Shading marks the expected transit. Bars show one standard error per half-hour bin. Each map uses its own scale.",
        fontsize=9.8,
        color=muted,
    )
    fig.text(
        0.06,
        0.024,
        "Lighter colors indicate a closer fit. Circles mark the best fit and crosses mark the target. The upper map gives a weak position constraint.",
        fontsize=9.8,
        color=muted,
    )
    fig.savefig("k1848.png", dpi=122, facecolor=paper)
    plt.close(fig)


if __name__ == "__main__":
    plot()
