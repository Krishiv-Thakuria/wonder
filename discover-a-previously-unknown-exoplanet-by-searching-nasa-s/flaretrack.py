"""Visualize the flash and test the effect of omitting each brightening."""

import matplotlib.pyplot as plt

from emberbridge import base, day, np, profile, read, retrieve, write
from emberharmonic import locate
from emberrun import selected


def run():
    rows = [v for v in read(base / "flare1927_input.csv") if selected(v)]
    t, y, _, sha = retrieve(rows[0]["file"])
    assert sha == rows[0]["sha"]
    out = []
    for row in rows:
        w, indices = locate(t, row)
        a, z, dep, ok = profile(t, y, w)
        ix = indices[(indices >= 0) & (indices < len(a))]
        ix = ix[ok[ix]]
        vals = -a[ix]
        mx = int(np.argmax(vals))
        order = np.argsort(-vals)
        for i, j in enumerate(ix):
            out.append(
                {
                    "period": row["period"],
                    "mid": t[0] + (j - 0.5) / day,
                    "score": vals[i],
                    "raw": -dep[j, 0],
                    "pdc": -dep[j, 1],
                    "omit": (sum(vals) - vals[i]) / np.sqrt(len(vals) - 1),
                }
            )
        remaining = vals[order[2:]]
        print(
            row["period"],
            "omit largest",
            out[-len(vals) + mx]["omit"],
            "omit two",
            sum(remaining) / np.sqrt(len(remaining)),
        )
    write("flare1927_events.csv", out)
    # Plot measured changes from the pixel file. Each color scale is independent.
    images = read("flare1927_images.csv")
    coords = read("flare1927_centers.csv")
    when = float(max(out, key=lambda r: r["pdc"])["mid"])
    fig = plt.figure(figsize=(9, 7.6), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[0.66, 1.2])
    ax = fig.add_subplot(gs[0, :])
    u = (t - when) * 1440
    idx = (u >= -13) & (u <= 24)
    ax.plot(u[idx], y[idx, 1], ".-", lw=0.8, ms=4.5, color="#116c89")
    ax.axvspan(-1.8, 3.5, color="#ed912b", alpha=0.18, label="Pixel comparison")
    ax.set_title(
        "A sudden flash near WD 1927+111", loc="left", weight="bold", fontsize=14
    )
    ax.set_ylabel("Corrected flux (e⁻/s)")
    ax.set_xlabel("Minutes from the predicted peak in sector 81")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    for i, (key, title) in enumerate(
        [
            ("flash", "Extra light during the flash"),
            ("rotation", "Light varying every 9.134 days"),
        ]
    ):
        a = fig.add_subplot(gs[1, i])
        z = np.array([float(v[key]) for v in images]).reshape(11, 11)
        a.imshow(z, origin="lower", cmap="magma", vmin=0, interpolation="nearest")
        a.set(
            xlim=(3.2, 8),
            ylim=(3.8, 8.6),
            xlabel="Cutout column",
            ylabel="Cutout row",
        )
        a.set_title(title, loc="left", weight="bold", fontsize=11)
        for v, label, color, dx, dy in zip(
            coords[:2],
            ["White dwarf", "Red dwarf"],
            ["#5afff2", "#eef98a"],
            [-1.9, 1.0],
            [-1.1, 1.55],
        ):
            x = float(v["x"])
            y0 = float(v["y"])
            a.annotate(
                label,
                (x, y0),
                xytext=(x + dx, y0 + dy),
                ha="center" if dx > 0 else "left",
                color=color,
                fontsize=10,
                arrowprops={"arrowstyle": "-", "color": color},
            )
            a.scatter(
                x, y0, s=125, edgecolors="k", facecolor=color, linewidth=1, marker="o"
            )
        v = coords[i + 2]
        for c, wid in [("k", 4), ("white", 1.7)]:
            a.scatter(
                float(v["x"]),
                float(v["y"]),
                s=145,
                marker="+",
                color=c,
                linewidth=wid,
                zorder=8,
            )
    fig.text(
        0.5,
        -0.012,
        "Crosses show fitted centers. Each pixel map uses its own brightness scale.",
        ha="center",
        fontsize=10,
    )
    fig.savefig("flare1927.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    run()
