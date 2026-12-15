"""Visualize forecast drift into the comparison window at TOI-431."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt


def plot():
    z = read("lag431shape.csv")
    a = read("lagtimes.csv")
    c = read("lagfit.csv")[0]
    tr = next(r for r in read("trojanplan.csv") if r["id"] == "28")
    d = float(tr["width"]) * 1440
    dt = float(tr["period"]) * 1440 / 6
    e0 = float(tr["epoch"]) - dt / 1440
    p0 = float(tr["period"])

    def pred(x):
        return 1440 * (float(c["epoch"]) - e0 + x * (float(c["period"]) - p0))

    f, (l, r) = plt.subplots(1, 2, figsize=(11.7, 4.7))
    for j, row in enumerate(a):
        part = [u for u in z if u["sector"] == row["sector"]]
        t = np.array([int(u["minute"]) for u in part])
        y = np.array([float(u["ppm"]) for u in part])
        y = np.convolve(y, [0.25, 0.5, 0.25], "valid")
        l.plot(
            t[1:-1],
            y,
            lw=1.6,
            color=["#327795", "#244355", "#69AB9A", "#AE4E30", "#E49D42", "#77311E"][j],
            label="S" + str(int(row["sector"][1:])),
            alpha=0.87,
        )
    l.axvspan(dt - 1.7 * d, dt - 0.7 * d, color="#CA9257", alpha=0.17)
    l.axvspan(dt - 0.5 * d, dt + 0.5 * d, color="#426E91", alpha=0.15)
    l.axvline(0, lw=0.8, color="#474747", ls="--")
    l.set(
        xlim=(-55, 183),
        ylim=(-495, 135),
        xlabel="Minutes from the catalog transit time",
        ylabel="Corrected brightness (ppm)",
    )
    l.text(dt - 1.2 * d, -459, "Reference", ha="center", fontsize=9)
    l.text(dt, -459, "Test", ha="center", fontsize=9)
    l.legend(
        ncol=2, loc="lower right", fontsize=8, frameon=False, bbox_to_anchor=(1, 0.10)
    )
    l.set_title(
        "The known transit moves into the reference",
        loc="left",
        fontweight="bold",
        fontsize=12,
        pad=14,
    )
    xx = np.array([float(v["cycle"]) for v in a])
    yy = np.array([float(v["corr_min"]) for v in a])
    r.plot(
        xx,
        pred(xx),
        color="#2a3e47",
        ls="--",
        lw=1.2,
        label="Fit to first three sectors",
    )
    r.axhspan(dt - 1.7 * d, dt - 0.7 * d, color="#CA9257", alpha=0.17)
    r.scatter(xx[:3], yy[:3], color="#2f7587", s=46, label="First three sectors")
    r.scatter(xx[3:], yy[3:], color="#B14B21", s=46, label="Later sectors")
    r.set(
        xlabel="Orbit number relative to catalog epoch",
        ylabel="Transit delay (minutes)",
        ylim=(-9, 93),
    )
    r.legend(frameon=False, fontsize=9, loc="lower right")
    r.set_title(
        "A period difference under one second adds up",
        loc="left",
        fontweight="bold",
        fontsize=12,
        pad=14,
    )
    print("timing errors in minutes", np.round(yy[3:] - pred(xx[3:]), 2))
    print("previous reference interval", dt - 1.7 * d, dt - 0.7 * d)
    for ax in (l, r):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.13)
        ax.set_axisbelow(True)
    f.tight_layout(pad=1.35)
    f.savefig("lag431.png", dpi=155)


if __name__ == "__main__":
    plot()
