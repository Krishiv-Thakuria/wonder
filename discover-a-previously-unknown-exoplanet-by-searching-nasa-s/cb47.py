"""Compare the leading Kepler-47 training forecast to a Newtonian timing reference."""

from cbflux import read, np
from beatlist import write
from scipy.optimize import brentq
import matplotlib.pyplot as plt


def run():
    select = lambda r: r["kic"] == "10020423" and r["rank"] == "1" and r["sign"] == "1"
    r = next(r for r in read("cbcontroltest.csv") if select(r))
    v = next(v for v in read("cbcontrols.csv") if v["kic"] == r["kic"])
    e, p, h, b, t0 = map(float, (r["epoch"], r["period"], r["shift"], v["p"], v["t0"]))
    g = read("cbgravity.csv")
    t = np.array([float(v["gravity_bkjd"]) for v in g])
    err = np.array([float(v["model_diff_min"]) for v in g])
    i = np.arange(len(t))
    x = e + p * i
    mid = np.array(
        [
            brentq(
                lambda a: a + h * np.sin((a - t0) * 2 * np.pi / b) - c,
                c - h - 0.01,
                c + h + 0.01,
            )
            for c in x
        ]
    )
    phase = (mid - x) * 24
    residual = (mid - t) * 1440
    visits = {
        int(r["cycle"]): r
        for part in ("train", "test")
        for r in read("cbcontrol" + part + "events.csv")
        if select(r)
    }
    assert len(visits) == int(r["n"]) + int(r["held_n"])
    print(
        "motion range [h]",
        min(phase),
        max(phase),
        "approximate clock vs gravity |min| median/max",
        np.median(abs(residual)),
        max(abs(residual)),
    )
    print("gravity vs literature |min| median/max", np.median(abs(err)), max(abs(err)))
    out = []
    for j in i:
        row = visits.get(j, {})
        out.append(
            dict(
                cycle=j + 1,
                x=x[j],
                center=mid[j],
                forecast_minus_gravity_min=residual[j],
                part=row.get("part", "missing"),
                q=row.get("q", ""),
                pdc=row.get("pdc", ""),
                sap=row.get("sap", ""),
            )
        )
    write("cb47.csv", out)
    fig, (ax, ay) = plt.subplots(
        2, 1, figsize=(10.2, 6.7), sharex=True, gridspec_kw={"height_ratios": [1.2, 1]}
    )
    fig.subplots_adjust(top=0.80, left=0.107, right=0.974, bottom=0.115, hspace=0.27)
    ink = "#1d2f43"
    train = "#248078"
    test = "#c05829"
    fig.text(
        0.106,
        0.93,
        "Kepler-47 b  /  A planet crossing a moving star",
        fontsize=20,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.107,
        0.867,
        "Known planet used for calibration   •   31 crossings in four years of Kepler observations",
        fontsize=12,
        color="#475e70",
    )
    for a in [ax, ay]:
        a.spines[:].set_visible(False)
        a.grid(axis="y", color="#d5dee4", lw=0.6)
        a.tick_params(length=0, labelcolor=ink, pad=6)
        a.axhline(0, c=ink, lw=0.9)
        a.set_axisbelow(True)
    u = i + 1
    ax.plot(u, phase, color=train, lw=1.6, label="Moving-star forecast")
    ax.scatter(
        u,
        (t - x) * 24,
        s=37,
        marker="o",
        facecolors="white",
        edgecolors=ink,
        linewidths=1.25,
        label="Five-body calculation",
        zorder=4,
    )
    ax.set(ylim=(-16, 22), yticks=[-12, -6, 0, 6, 12], ylabel="Timing shift (hours)")
    ax.legend(frameon=False, loc="upper left", ncol=2, fontsize=10)
    for typ, col, label in [
        ("train", train, "Fitted quarters"),
        ("test", test, "Set-aside quarters"),
    ]:
        a = [j for j in visits if visits[j]["part"] == typ]
        height = [min(float(visits[j][s]) for s in ["pdc", "sap"]) for j in a]
        print(label, len(a), sum(h > 0 for h in height))
        ay.bar(np.array(a) + 1, height, width=0.73, color=col, label=label)
    missing = [j + 1 for j in i if j not in visits]
    ay.scatter(
        missing,
        [0] * len(missing),
        s=33,
        color="#8595a0",
        marker="x",
        label="No usable window",
        zorder=3,
    )
    ay.set(
        ylim=(-1.9, 7.25),
        xlim=(0.3, 31.7),
        xticks=np.arange(1, 32, 2),
        yticks=[0, 2, 4],
        xlabel="Crossing number",
        ylabel="Dip score",
    )
    ay.legend(frameon=False, ncol=3, loc="upper left", fontsize=10)
    fig.text(
        0.105,
        0.021,
        "Positive bars indicate dimming in both light curves. All quarters were previously inspected in a pilot.",
        color="#475e70",
        fontsize=9.7,
    )
    fig.savefig("cb47.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    run()
