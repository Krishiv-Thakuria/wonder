"""Plot light-loss motion and sensitivity to three different timing models."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cmonepath import np, source, names, write


def season(rows):
    cols = []
    for key in names:
        for label, lo, hi in (
            ("2019–20", 2019, 2021),
            ("2022", 2021, 2024),
            ("2024", 2024, 2026),
        ):
            a = [r for r in rows if r["fit"] == key and lo <= float(r["year"]) < hi]
            get = lambda k: np.array([float(r[k]) for r in a])
            amp = get("amp")
            sig = get("sig_along")
            weight = (amp / sig) ** 2
            t = np.average(get("year"), weights=weight)
            rate = get("rate")[0]
            b = np.sum(get("along") * amp / sig**2) / sum(weight)
            cols.append(
                dict(
                    fit=key,
                    label=label,
                    n=len(a),
                    year=t,
                    relative=b,
                    absolute=b + (t - 2023) * rate,
                    error=1 / np.sqrt(sum(weight)),
                )
            )
    return cols


def run():
    result = source("cmonepath.csv")
    points = season(source("cmonepath_visits.csv"))
    write("cmroute.csv", points)
    data = [
        r for r in result if r["direction"] == "along" and r["weight"] == "observed"
    ]
    dark = "#142e3d"
    light = "#56717f"
    teal = "#007870"
    gold = "#bc5c2e"
    blue = "#336fa2"
    bg = "#f9faf8"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": dark,
            "axes.labelcolor": light,
            "axes.edgecolor": light,
            "xtick.color": light,
            "ytick.color": light,
        }
    )
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(11, 5.9), gridspec_kw={"width_ratios": [1.18, 1]}
    )
    fig.subplots_adjust(top=0.73, left=0.085, right=0.962, bottom=0.258, wspace=0.46)
    fig.patch.set_facecolor(bg)
    fig.text(
        0.054,
        0.932,
        "CM DRACONIS     /     TESS PIXEL PHOTOMETRY",
        fontsize=10,
        weight="bold",
        color=teal,
    )
    fig.text(
        0.054,
        0.854,
        "Does the missing light move with the stars?",
        fontsize=20,
        weight="bold",
    )
    for a in (ax, bx):
        a.set_facecolor(bg)
        for k in ("top", "right", "left"):
            a.spines[k].set_visible(False)
        a.tick_params(axis="y", length=0)
    ax.set_title(
        "Position along the binary’s motion",
        fontsize=12,
        weight="bold",
        loc="left",
        pad=14,
    )
    ax.set_ylabel("Sky offset (arcseconds)")
    ax.grid(axis="y", color="#dae1e0", lw=0.7)
    a = [r for r in points if r["fit"] == "plane_sap6"]
    rate = float(data[0]["expected"])
    x = np.linspace(2019.3, 2025, 100)
    fixed = next(
        r
        for r in source("cmstationary.csv")
        if r["fit"] == "plane_sap6"
        and r["depths"] == "observed"
        and float(r["expected"]) == 0
    )
    ax.plot(x, (x - 2023) * rate, color=teal, lw=2.2, label="CM Dra")
    ax.axhline(
        float(fixed["intercept"]),
        ls="--",
        color=gold,
        lw=1.7,
        label="Stationary source",
    )
    ax.errorbar(
        [r["year"] for r in a],
        [r["absolute"] for r in a],
        yerr=[r["error"] for r in a],
        fmt="o",
        ms=7,
        lw=2,
        capsize=4,
        color=dark,
        label="Light deficit",
        zorder=4,
    )
    ax.set_xticks([2020, 2022, 2024])
    ax.set_xlim(2019.2, 2025.2)
    ax.set_ylim(top=max(6.0, ax.get_ylim()[1]))
    ax.legend(
        loc="upper left",
        facecolor=bg,
        framealpha=1.0,
        edgecolor="none",
        frameon=True,
        fontsize=9,
        handlelength=1.7,
    )
    bx.set_title("Estimated motion", fontsize=12, weight="bold", loc="left", pad=14)
    bx.axvline(0, color=gold, lw=1.7, ls="--")
    bx.axvline(rate, color=teal, lw=2.2)
    for i, r in enumerate(data):
        y = 2 - i
        v = float(r["slope"])
        err = float(r["error"])
        bx.errorbar(
            v,
            y,
            xerr=err,
            fmt="o",
            ms=7,
            capsize=4,
            lw=2,
            color=dark if not i else blue,
            zorder=4,
        )
        bx.text(
            v,
            y + 0.20,
            f"{v:.2f} ± {err:.2f}",
            size=10,
            ha="center",
            bbox=dict(facecolor=bg, edgecolor="none", pad=1.2),
            weight="bold",
            color=dark if not i else blue,
        )
    bx.set_yticks([0, 1, 2], ["Original", "Tilted", "Coplanar"])
    bx.set_ylim(-0.58, 2.72)
    bx.set_xlabel("Arcseconds per year", labelpad=6)
    bx.set_xlim(
        -0.35,
        max(3.35, max(float(r["slope"]) + float(r["error"]) for r in data) + 0.25),
    )
    fig.text(
        0.054,
        0.096,
        "The seasonal points use the coplanar fit. Zero marks the binary’s position in 2023. Bars show approximate errors.",
        fontsize=10,
    )
    fig.text(
        0.054,
        0.051,
        "All three fits use the same TESS images. Motion can test a stationary blend. It cannot identify a planet.",
        fontsize=10,
        color=light,
    )
    fig.savefig("cmroute.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    run()
