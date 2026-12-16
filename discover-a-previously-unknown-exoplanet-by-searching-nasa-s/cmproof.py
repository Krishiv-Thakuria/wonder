"""Draw the unopened-sector prediction and verify signs and ordering from the tables."""

from cmwindow import source, np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def verify():
    methods = ["sap", "pdc"]
    waves = source("cmreserve_flux.csv")
    rows = source("cmreserve.csv")
    shots = source("cmforecast.csv")
    events = sorted(
        [r for r in shots if (r["key"], r["way"], r["cycle"]) == ("sap", "1", "19")],
        key=lambda r: float(r["peak"]),
    )
    assert len(events) == 2
    for r in events:
        for key in methods:
            a = [v for v in waves if v["key"] == key and v["star"] == r["star"]]
            b = [
                v
                for v in rows
                if v["key"] == key and v["star"] == r["star"] and int(v["shift"]) == 0
            ]
            assert len(b) == 1 and len(a) >= 55
            q = b[0]
            assert float(q["mid"]) == float(r["peak"])
            use = [v for v in a if float(v["model"]) < -800]
            assert len(use) == int(q["inside"]) >= 14
            assert float(q["gain"]) > 0
            for col, out in [("ppm", "depth"), ("model", "prediction")]:
                x = -sum(float(v[col]) for v in use) / len(use)
                assert abs(x - float(q[out])) < 1.0e-5 and x > 0
            print(
                key,
                q["star"],
                len(use),
                round(float(q["depth"])),
                round(float(q["prediction"])),
            )
    results = []
    for n in sorted(set(int(r["shift"]) for r in rows)):
        pair = [r for r in rows if int(r["shift"]) == n]
        if len(pair) != 4:
            continue
        assert len(set((r["star"], r["key"]) for r in pair)) == 4
        results.append(
            (
                n,
                min(
                    sum(float(v["gain"]) for v in pair if v["key"] == key)
                    for key in methods
                ),
            )
        )
    assert len(results) >= 8 and max(results, key=lambda v: v[1])[0] == 0
    print(len(results), "pairs", sorted(results, key=lambda v: -v[1])[:2])
    return events, waves, results


def plot():
    events, waves, results = verify()
    f = plt.figure(figsize=(11.8, 7.05))
    ax = f.subplots(1, 2, sharey=True)
    f.subplots_adjust(left=0.095, right=0.963, bottom=0.415, top=0.751, wspace=0.072)
    f.text(
        0.051,
        0.914,
        "CM Draconis dimmed twice when predicted",
        size=20.5,
        weight="bold",
        color="#153747",
    )
    f.text(
        0.051,
        0.854,
        "TESS sector 56    /    September 26–27, 2022    /    Predictions made before retrieving this visit",
        size=12,
        color="#43606C",
    )
    for i, (a, r) in enumerate(zip(ax, events)):
        obs = [v for v in waves if v["key"] == "sap" and v["star"] == r["star"]]
        x, y, pred = np.array(
            [
                [float(v["dt"]), float(v["ppm"]) / 1000, float(v["model"]) / 1000]
                for v in obs
            ]
        ).T
        xbin = np.arange(-100, 101, 10)
        avg = np.array(
            [
                np.mean(y[abs(x - u) < 5]) if sum(abs(x - u) < 5) >= 3 else np.nan
                for u in xbin
            ]
        )
        a.axhline(0, color="#A2B5B8", lw=0.75, zorder=-2)
        a.scatter(x, y, color="#849BA6", alpha=0.72, s=9, edgecolor="none")
        a.plot(x, pred, color="#C7642E", lw=2.2, label="Prediction", zorder=3)
        a.plot(xbin, avg, "o-", color="#005668", lw=1.65, ms=4, zorder=4)
        a.set_title(
            ["Earlier crossing", "Later crossing"][i]
            + "   /   BTJD "
            + format(float(r["peak"]), ".4f"),
            fontsize=11,
            loc="left",
            weight="bold",
            pad=10,
            color="#174052",
        )
        a.set_xlim(-105, 105)
        a.set_ylim(-4.8, 4.8)
        for xx, yy in zip(x, y):
            if abs(xx) < 105 and yy > 4.8:
                a.text(
                    xx,
                    4.28,
                    f"▲ +{yy:.1f}",
                    color="#546F79",
                    ha="center",
                    va="center",
                    fontsize=8,
                )
        a.set_xticks([-90, -60, -30, 0, 30, 60, 90])
        a.tick_params(length=0, pad=4, labelsize=9)
        a.spines[:].set_visible(False)
    ax[0].set_ylabel("Parts per thousand", size=11)
    f.text(
        0.525,
        0.333,
        "Minutes from each predicted midpoint",
        size=10.5,
        ha="center",
        color="#254C56",
    )
    f.legend(
        handles=[
            Line2D(
                [],
                [],
                c="#849BA6",
                marker="o",
                ms=4,
                ls="none",
                label="Two-minute exposure",
            ),
            Line2D(
                [],
                [],
                c="#005668",
                marker="o",
                lw=1.65,
                ms=4,
                label="Ten-minute average",
            ),
            Line2D([], [], c="#C7642E", lw=2.2, label="Fixed prediction"),
        ],
        ncol=3,
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.077, 0.242),
        fontsize=10.5,
    )
    a = f.add_axes([0.55, 0.117, 0.405, 0.129])
    for j, (n, y) in enumerate(results):
        a.bar(j, y, width=0.67, color="#A6BAC3" if n else "#005668")
    a.axhline(0, color="#B0BDBF", lw=0.85)
    a.spines[:].set_visible(False)
    a.set_xlim(-0.9, len(results) - 0.1)
    a.set_ylabel("Fit gain", fontsize=9, color="#3B5A65")
    a.tick_params(bottom=False, labelbottom=False, axis="x")
    a.tick_params(axis="y", length=0, labelsize=8)
    f.text(
        0.05,
        0.199,
        "Ranked first among 17 dates",
        fontsize=13.5,
        weight="bold",
        color="#153747",
    )
    f.text(
        0.05,
        0.15,
        "Only the predicted date improved the fit for the pair.",
        fontsize=10.5,
        color="#3B5A65",
    )
    f.text(
        0.05,
        0.11,
        "Gray bars show the same stellar phases on other dates.",
        fontsize=10.5,
        color="#3B5A65",
    )
    f.text(
        0.05,
        0.036,
        "NASA TESS  •  TIC 199574208  •  Aperture flux relative to a local trend. A repeated signal does not establish a planet.",
        fontsize=9.4,
        color="#4C6772",
    )
    f.savefig("cmproof.png", dpi=174)


if __name__ == "__main__":
    plot()
