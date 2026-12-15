"""Contrast the selected dips with the interleaved cycles of faster variations."""

from backcycles import read, summarize, np
import matplotlib.pyplot as plt


def plot():
    rows = read("backcyclepred.csv")
    data = read("backcycles.csv")
    curves = read("backcyclefold.csv")
    summarize(rows, data)
    f, axes = plt.subplots(2, 2, figsize=(11.4, 6.9), width_ratios=[1.7, 1])
    for i, (r, (a, b)) in enumerate(zip(rows, axes)):
        k = r["epic"]
        period = float(r["shorter"])
        g = [
            v
            for v in data
            if v["epic"] == k and v["mode"] == "short" and int(v["masked_usable"])
        ]
        for j, color, name in [
            (0, "#0E6F81", "Additional dates"),
            (1, "#C24B1C", "Original dates"),
        ]:
            y = [v for v in g if int(v["selected"]) == j]
            assert all(
                int(v["selected"]) == (int(v["cycle"]) % int(r["short_step"]) == 0)
                for v in y
            )
            a.scatter(
                [float(v["btjd"]) for v in y],
                [float(v["masked_cor"]) / 1000 for v in y],
                s=32 if j else 21,
                marker="o" if j else "D",
                color=color,
                label=name,
            )
        a.set_ylim(bottom=0)
        a.set_ylabel("Local loss (ppt)")
        a.set_title(
            f"EPIC {k}   /   {float(r['period']):.5f} days predicted",
            loc="left",
            fontsize=12,
            weight="bold",
            pad=10,
        )
        if not i:
            a.legend(frameon=False, ncol=2, loc="lower left", fontsize=9)
        z = [v for v in curves if v["epic"] == k]
        phase = np.array([float(v["phase"]) for v in z])

        def col(key):
            return np.array([float(v[key]) for v in z]) / 1000

        b.fill_between(phase, col("q16"), col("q84"), color="#077080", alpha=0.18)
        b.plot(phase, col("cor"), color="#0E6F81", lw=1.7)
        b.axvline(0, c="#b2491e", ls="--", lw=1)
        b.set_ylabel("Relative flux (ppt)")
        b.set_title(
            f"{period:.5f} days   /   all phases",
            loc="left",
            fontsize=12,
            weight="bold",
            pad=10,
        )
        for ax in (a, b):
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(alpha=0.13)
            ax.set_axisbelow(True)
    axes[1, 0].set_xlabel("Time (BJD − 2457000)")
    axes[1, 1].set_xlabel("Phase from predicted minimum")
    f.tight_layout(pad=1.6)
    f.savefig("backcycles.png", dpi=155)


if __name__ == "__main__":
    plot()
