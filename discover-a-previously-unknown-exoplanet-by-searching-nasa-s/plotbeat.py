"""Timing errors of modulated versus separately optimized linear ephemerides."""

from beatverify import actual, read, write, Path, np
import matplotlib.pyplot as plt
import sys

examples = ("Kepler-24 c", "Kepler-279 d", "Kepler-54 b", "Kepler-128 c")


def collect():
    truth = actual()
    fixed = {r["kic"]: r for r in read("beatfixed.csv")}
    clocks = {r["kic"]: r for r in read("beatphases.csv")}
    out = []
    for r in read("beatcomparison.csv"):
        k = r["kic"]
        if r["name"] not in examples:
            continue
        u = read(Path("beatpool") / (k + ".csv"))[0]
        f = fixed[k]
        anchor = clocks[k]
        t = np.array(truth[r["hidden"]])

        def nearest(v):
            p, e = float(v["period"]), float(v["epoch"])
            return e + p * np.rint((t - e) / p)

        tm = nearest(u)
        pred = tm - float(u["mode"]) * float(u["width"]) * np.sin(
            (tm - 800) * 2 * np.pi / float(anchor["cycle"]) + float(anchor["phase"])
        )
        lin = nearest(f)
        assert np.isclose(np.median(abs(pred - t)) * 1440, float(r["median_min"]))
        assert np.isclose(np.median(abs(lin - t)) * 1440, float(r["fixed_min"]))
        for a, b, c in zip(t, lin, pred):
            out.append(dict(kic=k, name=r["name"], measured=a, linear=b, adjusted=c))
    write("beatobserved.csv", out)


def figure():
    pts = read("beatobserved.csv")
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b0bdc2",
            "text.color": "#142e41",
            "axes.labelcolor": "#365162",
            "xtick.color": "#476172",
            "ytick.color": "#476172",
            "font.size": 10,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True)
    fig.subplots_adjust(
        left=0.10, right=0.97, bottom=0.16, top=0.78, hspace=0.46, wspace=0.16
    )
    fig.text(
        0.044, 0.92, "When a planet crosses early or late", weight="bold", fontsize=18
    )
    fig.text(
        0.044,
        0.865,
        "Four known companions that favored a changing transit time in the search data",
        fontsize=12,
    )
    for a, name in zip(axes.ravel(), examples):
        rows = [r for r in pts if r["name"] == name]
        t, l, u = [
            np.array([float(r[k]) for r in rows])
            for k in ("measured", "linear", "adjusted")
        ]
        x = (t - l) * 1440
        model = (u - l) * 1440
        a.axhline(0, color="#c15e31", ls="--", label="Fixed period")
        a.plot(t, model, lw=2.15, c="#06786e", label="Timing adjustment")
        a.scatter(
            t,
            x,
            s=14,
            edgecolor="white",
            linewidth=0.4,
            color="#193750",
            zorder=3,
            label="Published transit centers",
        )
        a.set_title(name, loc="left", fontsize=11, fontweight="bold")
        a.set_title(
            f"{np.median(abs(x)):.0f} → {np.median(abs(x - model)):.0f} min",
            loc="right",
            fontsize=10,
            color="#007366",
        )
        a.set_xticks([200, 600, 1000, 1400])
    fig.text(
        0.022,
        0.48,
        "Minutes from the best fixed-period prediction",
        rotation=90,
        va="center",
    )
    fig.text(0.52, 0.095, "Observation date (BKJD)", ha="center")
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        ncol=3,
        loc="lower center",
        frameon=False,
    )
    fig.savefig("beatadjust.png", dpi=145)


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        collect()
    figure()
