"""Check both local comparison intervals for the strongest TESS event on K2-219."""

from backward import forward_data, read, write, Path, np, cache, contrast
from chainwings import measure, summarize
from compact109 import collect
import sys
import matplotlib.pyplot as plt


def run():
    k = "220592745"
    row = next(u for u in read("backhosts.csv") if u["epic"] == k)
    if "--fetch" in sys.argv:
        from backrun import run_one

        cache.mkdir(exist_ok=True)
        for name in row["tess"].split():
            collect(name)
        run_one(row, Path("backscan"))
    a = forward_data(row, False)
    r = read("backscan/" + k + "/pred.csv")[0]
    write("clock219.csv", [r])
    d = float(r["width"])
    events = [
        u for u in read("backscan/" + k + "/ev.csv") if u["rank"] == u["sign"] == "1"
    ]
    write("events219.csv", events)
    measured = measure(a, r, [dict(q=v["sector"], t=v["center"]) for v in events])
    write("wings219.csv", measured)
    results = []
    for v in events:
        parts = a[int(v["sector"])]
        mid = float(v["center"])
        val, ok = contrast(*parts, np.array([mid]), d)
        assert ok[0] and np.allclose(
            val[0], [float(v["corrected_ppm"]), float(v["raw_ppm"])], atol=1e-5
        )
        t, y = parts
        idx = abs(t - mid) < 3.4 * d
        for u, (c, b) in zip(t[idx], y[idx]):
            results.append(
                dict(
                    sector=v["sector"], t=mid, offset=(u - mid) / d, corrected=c, raw=b
                )
            )
    write("points219.csv", results)


def report():
    rows = read("wings219.csv")
    ev = read("events219.csv")
    top = max(ev, key=lambda x: float(x["corrected_ppm"]))
    for group in (rows, [r for r in rows if float(r["t"]) != float(top["center"])]):
        print("complete windows", len(group))
        values = summarize(group)
        print(
            "center",
            *[round(values["center_" + k]) for k in ["pdc", "pdc_se", "sap", "sap_se"]],
        )
    print("peak", top["center"], top["corrected_ppm"], top["raw_ppm"])
    print([v for v in rows if float(v["t"]) == float(top["center"])])
    remaining = [v for v in ev if v != top]
    print(
        "score without peak",
        sum(float(v["combined_z"]) for v in remaining) / np.sqrt(len(remaining)),
    )
    return top


def plot(top):
    d = float(read("clock219.csv")[0]["width"])
    points = [v for v in read("points219.csv") if v["t"] == top["center"]]
    x, y, r = np.array(
        [[float(v[k]) for k in ("offset", "corrected", "raw")] for v in points]
    ).T
    fig, ax = plt.subplots(figsize=(10.7, 5.1))
    fig.subplots_adjust(left=0.117, right=0.969, bottom=0.224, top=0.735)
    fig.text(
        0.05,
        0.887,
        "A bright comparison interval creates an apparent dip",
        size=17,
        weight="bold",
        color="#17374a",
    )
    fig.text(
        0.05,
        0.809,
        "K2-219   /   TESS sector 43   /   Time relative to the strongest event on the 4.93544-day trial",
        size=11.5,
        color="#46677a",
    )
    for a, b, c in [
        (-3.4, -1.9, "#f0f4f5"),
        (-1.64, -0.7, "#fde2bd"),
        (-0.5, 0.5, "#c5eee6"),
        (0.7, 1.64, "#fde2bd"),
        (1.9, 3.4, "#f0f4f5"),
    ]:
        ax.axvspan(a, b, color=c, zorder=0)
    for z, color, label, mark in [
        (r, "#c0672f", "Raw", "^"),
        (y, "#176076", "Corrected", "o"),
    ]:
        ax.scatter(
            x,
            z / 1e4,
            color=color,
            s=8,
            alpha=0.73,
            edgecolors="none",
            marker=mark,
            label=label,
        )
    ind = abs(x) >= 1.9
    ax.plot(
        x,
        np.polyval(np.polyfit(x[ind], y[ind] / 1e4, 1), x),
        color="#112d37",
        lw=1.3,
        ls="--",
    )
    xticks = np.arange(-6, 7, 2)
    ax.set(
        xlim=(-3.4, 3.4),
        xticks=xticks / (d * 24),
        xticklabels=xticks,
        ylabel="Brightness change (%)",
        xlabel="Hours from expected mid-transit",
    )
    ax.legend(loc="upper left", frameon=False, markerscale=2)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    fig.text(
        0.05,
        0.046,
        "Green marks the trial transit. Orange marks the original comparison intervals. Gray marks the baseline used for the dashed line.",
        color="#426478",
        size=10,
    )
    fig.savefig("wings219.png", dpi=135)
    plt.close()


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        run()
    plot(report())
