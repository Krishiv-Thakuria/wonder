"""Compare the original ground photometry to held TESS measurements."""

from paircep import csv, np, Path, get
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


def run():
    predict, p, e = get()
    data = list(csv.DictReader(Path("paircepphase.csv").open()))
    scales = list(csv.DictReader(Path("paircepscale.csv").open()))
    train = np.median([float(v["sap"]) for v in scales if v["mode"] == "train"])
    amp = [
        float(v["after"])
        for v in csv.DictReader(Path("paircep.csv").open())
        if v["method"] == "train" and v["passing"] == "1"
    ]
    assert max(amp) < 3
    x, m, err = np.loadtxt("ogle303_0451.dat").T
    phase = ((x - (2457000 - 2450000) - e) / p + 0.3) % 1 - 0.3
    y = 10 ** (-0.4 * m)
    xx = np.linspace(-0.3, 0.7, 501)
    yy = predict(xx * p + e)
    norm = np.median(y / (1 + predict(x - (2457000 - 2450000))))
    phase2 = np.arange(-15, 35) / 50
    z = np.array(
        [
            [
                float(v["sap"])
                for v in data
                if v["mode"] == "test" and float(v["phase"]) == j % 50 / 50
            ]
            for j in range(-15, 35)
        ]
    )
    print(
        "directions",
        z.shape,
        "corr",
        np.corrcoef(np.median(z, axis=1), predict(phase2 * p + e))[0, 1],
    )
    ink = "#13283b"
    bg = "#fbfaf6"
    muted = "#45586d"
    line = "#c94229"
    fig = plt.figure(figsize=(11.5, 6.5), facecolor=bg)
    fig.text(
        0.085,
        0.925,
        "TIC 30313682     /     TESS AND OGLE",
        fontsize=10,
        color=muted,
        weight="bold",
    )
    fig.text(
        0.085,
        0.85,
        "A nearby Cepheid explains four false alarms",
        fontsize=23,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.085,
        0.785,
        "The same 2.3645-day pulse appears in ground observations of the neighbor and in the TESS aperture.",
        fontsize=11.5,
        color=muted,
    )
    for i in range(2):
        a = fig.add_axes([0.094 + 0.464 * i, 0.26, 0.38, 0.366])
        a.set_facecolor(bg)
        a.spines[:].set_visible(False)
        a.axhline(0, color="#c7d3d3", lw=1)
        a.tick_params(length=0, labelsize=10, colors=muted, pad=5)
        a.set_xlim(-0.3, 0.7)
        a.set_xlabel("Phase relative to peak brightness", color=muted, labelpad=9)
        if i == 0:
            a.scatter(
                phase, (y / norm - 1) * 100, color="#446c81", alpha=0.48, s=14, lw=0
            )
            a.plot(xx, yy * 100, color=line, lw=2.2)
            a.yaxis.set_major_formatter(PercentFormatter(100, 0))
            a.set_title(
                "OGLE   /   438 measurements",
                color=ink,
                size=13,
                loc="left",
                pad=14,
                weight="bold",
            )
        else:
            a.plot(xx, yy * train / 1.0e4, color=line, lw=2.2)
            a.scatter(
                phase2,
                np.median(z, axis=1) / 1.0e4,
                color=ink,
                s=23,
                lw=0.5,
                edgecolors=bg,
                zorder=5,
            )
            a.yaxis.set_major_formatter(PercentFormatter(100, 2))
            a.set_title(
                "TESS   /   9 comparison visits",
                color=ink,
                size=13,
                loc="left",
                pad=14,
                weight="bold",
            )
    fig.text(
        0.085,
        0.113,
        "Red shows the ground-based pulse, scaled on the original TESS visits. Dots show measured brightness changes.",
        fontsize=10.7,
        color=ink,
    )
    fig.text(
        0.085,
        0.055,
        "The TESS points are medians by phase outside stellar eclipses and forecast windows. The two panels use different scales.",
        fontsize=9.8,
        color=muted,
    )
    fig.savefig("paircep.png", dpi=124)


if __name__ == "__main__":
    run()
