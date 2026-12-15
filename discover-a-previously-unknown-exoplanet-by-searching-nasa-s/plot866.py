"""The four deepest trial events track the secondary eclipse next door."""

from subtract866 import read, base, forecast, np
from matplotlib import pyplot as plt
import sys


def plot():
    g = read(base / "gaia866.csv")[0]
    ev = read(base / "events866.csv")
    positions = read(base / "motion866.csv")
    r, _ = forecast()
    x = (
        (float(g["RA_ICRS"]) - float(r["ra"]))
        * 3600
        * np.cos(np.deg2rad(float(r["dec"])))
    )
    y = (float(g["DE_ICRS"]) - float(r["dec"])) * 3600
    ink = "#112f46"
    note = "#51657c"
    accent = "#b34b20"
    teal = "#007977"
    faint = "#dce4ec"
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(12, 5.8), gridspec_kw={"width_ratios": [1.2, 1]}
    )
    fig.subplots_adjust(left=0.085, right=0.98, wspace=0.26, bottom=0.28, top=0.695)
    fig.text(
        0.038,
        0.904,
        "Eight predicted dips, one variable neighbor",
        color=ink,
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.04,
        0.824,
        "EPIC 211825866    /    K2 prediction every 6.332 days    /    TESS sectors 44–46",
        color=note,
        fontsize=11,
    )
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, labelcolor=ink, labelsize=10)
        ax.yaxis.grid(color=faint)
        ax.axhline(0, lw=1, color="#a8b9cb")
    a.set_title(
        "The same four dips recur in the binary model",
        loc="left",
        color=ink,
        fontsize=11,
        weight="bold",
        pad=12,
    )
    ii = np.arange(1, 9)
    for key, delta, c, title in [
        ("original", -0.18, ink, "Measured"),
        ("template", 0.18, accent, "Model from other orbits"),
    ]:
        vals = np.array([float(v[key + "_corrected_ppm"]) for v in ev]) / 1e4
        a.bar(ii + delta, vals, width=0.34, color=c, label=title)
    a.set_xticks(ii)
    a.set_yticks(np.arange(0, 1.01, 0.2))
    a.set_ylabel("Apparent dimming (%)", color=ink, labelpad=7)
    a.set_xlabel("Usable predicted event in time order", labelpad=9, color=ink)
    a.set_ylim(-0.08, 1.23)
    a.legend(
        loc="upper left",
        bbox_to_anchor=(0, 1.04),
        frameon=False,
        ncol=2,
        fontsize=9.5,
        labelcolor=ink,
    )
    b.set_title(
        "Where the aperture loses light",
        loc="left",
        color=ink,
        fontsize=11,
        weight="bold",
        pad=12,
    )
    b.set_xlim(-20.5, 3.2)
    b.set_ylim(-4.6, 7.6)
    b.set_aspect("equal", adjustable="box")
    b.xaxis.grid(color=faint)
    b.scatter(0, 0, marker="*", color=ink, s=140, zorder=5)
    b.scatter(x, y, marker="*", color=accent, s=140, zorder=5)
    b.plot([x, 0], [y, 0], color=note, ls=":", lw=1)
    b.text(0.8, -1.55, "Target", color=ink, ha="right", fontsize=10)
    b.text(-20, 5.25, "Gaia binary", color=accent, ha="left", fontsize=10)
    for k, mark, col, lab in [
        ("deeper", "o", teal, "Deeper eclipse"),
        ("shallower", "s", "#7e5a9d", "Shallower eclipse"),
    ]:
        xy = []
        for s in ["44", "45", "46"]:
            u = [v for v in positions if v["event"] == k and v["sector"] == s]
            xy.append(
                [
                    sum(float(v["lost_" + key]) for v in u)
                    / sum(float(v["depth"]) for v in u)
                    for key in ["east", "north"]
                ]
            )
        b.scatter(
            *np.array(xy).T,
            c=col,
            s=48,
            marker=mark,
            edgecolor="white",
            linewidth=0.65,
            zorder=4,
            label=lab,
        )
    b.legend(
        frameon=False,
        loc="lower left",
        fontsize=9,
        ncol=2,
        handletextpad=0.3,
        columnspacing=0.9,
        labelcolor=ink,
    )
    b.set_xlabel("East of target (arcsec)", labelpad=8, color=ink)
    b.set_ylabel("North (arcsec)", color=ink)
    fig.text(
        0.04,
        0.103,
        "Each pair of bars compares one window with a model fitted away from the predicted dips. Each position is a sector average.",
        fontsize=9.5,
        color=note,
    )
    fig.text(
        0.04,
        0.059,
        "The aperture captures part of the light from the neighboring binary. Its measured position can shift toward the target.",
        fontsize=9.5,
        color=note,
    )
    fig.savefig("eclipse866.png", dpi=170)
    if "--preview" in sys.argv:
        fig.savefig("preview866.png", dpi=88)


if __name__ == "__main__":
    plot()
