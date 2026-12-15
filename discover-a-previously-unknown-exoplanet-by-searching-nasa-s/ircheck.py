"""Recheck the inferred infrared depths, comparison schedules and dilution scale."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt


def model():
    # Illustrative monochromatic blackbody ratios only, assuming both stars are
    # bound, unresolved, and the secondary loses 20% of its own flux in each band.
    for temp in [3000, 3250, 3500]:
        w = np.array([3.4, 4.6])
        ratio = (
            (0.231 / 1.31864) ** 2
            * np.expm1(14387.77 / (6353 * w))
            / np.expm1(14387.77 / (temp * w))
        )
        print(
            temp,
            "companion eclipse [ppm]",
            np.round(0.20e6 * ratio / (1 + ratio)).astype(int),
        )


def run():
    def key(r):
        return r["toi"], r["mode"]

    a = read("irsummary.csv")
    allpoints = read("irevents.csv")
    sims = read("irrot.csv")
    assert len(a) == 3 and len(sims) == 6144
    fig, axes = plt.subplots(3, 1, figsize=(10.4, 6.7), sharex=True)
    fig.subplots_adjust(top=0.8, left=0.21, right=0.95, bottom=0.2, hspace=0.23)
    ink = "#23354b"
    red = "#b13b22"
    fig.text(
        0.041,
        0.919,
        "Can infrared data test the TESS signals?",
        weight="bold",
        fontsize=19,
        color=ink,
    )
    fig.text(
        0.042,
        0.858,
        "NEOWISE   /   Apparent dimming measured at the predicted times and at other phases",
        fontsize=12,
        color=ink,
    )
    for ax, r in zip(axes, a):
        k, m = key(r)
        events = [v for v in allpoints if key(v) == key(r)]
        assert len(events) == int(r["n"]) and len(
            set(v["visit"] for v in events)
        ) == int(r["visits"])
        z = [v for v in sims if key(v) == key(r)]
        for i, v in enumerate(z):
            assert int(v["index"]) == i
            assert bool(int(v["keep"])) == (
                i > 0 and 0.7 * len(events) <= int(v["n"]) <= 1.3 * len(events)
            )
        for band in ["w1", "w2"]:
            assert np.isclose(np.mean([float(v[band]) for v in events]), float(r[band]))
            assert np.isclose(float(z[0][band]), float(r[band]))
        val = np.array([(float(v["w1"]) + float(v["w2"])) / 2 for v in z])
        s = val[[v["keep"] == "1" for v in z]]
        assert int(r["ge"]) == sum(s >= val[0]) and len(s) == int(r["comparisons"])
        low, med, high, limit = np.percentile(s, [16, 50, 84, 99])
        assert np.allclose(
            [low, med, high, limit], [float(r[c]) for c in ["q16", "q50", "q84", "q99"]]
        )
        print(
            k,
            m,
            len(events),
            int(r["visits"]),
            round(val[0]),
            "scatter",
            round((high - low) / 2),
            "99th percentile",
            round(limit),
            "ge",
            sum(s >= val[0]),
            len(s),
        )
        ax.hist(s / 1e4, bins=np.arange(-4, 4.05, 0.05), color="#abc5da", lw=0)
        ax.axvline(0, color=ink, lw=0.7, ls="--")
        ax.axvline(val[0] / 1e4, color=red, lw=2.2)
        label = (
            "TOI-"
            + k
            + "\n"
            + ("Nearby star timing" if m == "neighbor" else "Target timing")
        )
        ax.text(
            -0.03,
            0.49,
            label,
            va="center",
            ha="right",
            transform=ax.transAxes,
            fontsize=10.5,
            color=ink,
        )
        ax.text(
            0.985,
            0.78,
            f"{len(events)} exposures   {val[0] / 1e4:+.2f}%",
            ha="right",
            transform=ax.transAxes,
            color=red,
            fontsize=10,
        )
        ax.spines[:].set_visible(False)
        ax.set_yticks([])
        ax.tick_params(axis="x", length=0, pad=5, labelcolor=ink)
        ax.set_xlim(-1.75, 1.75)
    axes[-1].set_xlabel("Dimming in the combined W1 and W2 measurement (%)", color=ink)
    fig.text(
        0.041,
        0.069,
        "Blue bars show shifted dates with similar coverage. The red lines mark the measurements at the TESS timings.",
        color=ink,
        fontsize=10,
    )
    fig.text(
        0.041,
        0.031,
        "The optical dips are just 0.011% and 0.022%. This comparison cannot resolve them.",
        fontsize=10,
        color=ink,
    )
    fig.savefig("ircheck.png", dpi=148)
    plt.close(fig)
    model()


if __name__ == "__main__":
    run()
