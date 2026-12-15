"""Compare the predicted and measured local depth and the remaining central light loss."""

from beatlist import read
import numpy as np
import matplotlib.pyplot as plt


def run():
    table = read("twowaves.csv")
    f, axes = plt.subplots(1, 2, figsize=(10.8, 5.0))
    for ax, rank, p in zip(axes, ("1", "3"), ("1.82325", "1.37194")):
        rows = [r for r in table if r["model"] == "both" and r["rank"] == rank]

        def column(key):
            return np.array([float(v[key]) for v in rows]) / 1000

        x = column("synthetic")
        y = column("pdc")
        z = column("remain")
        assert np.allclose(y - x, z)
        lo = min(x.min(), y.min(), 0) - 0.5
        hi = max(x.max(), y.max()) + 0.5
        ax.axhline(0, lw=0.6, c="#455867", alpha=0.6)
        ax.axvline(0, lw=0.6, c="#455867", alpha=0.6)
        ax.plot([lo, hi], [lo, hi], c="#535658", ls="--", label="Equal depths")
        ax.scatter(
            x,
            y,
            c="#006078",
            s=20,
            edgecolor="white",
            linewidths=0.4,
            alpha=0.78,
            label="Observed minus local baseline, sign reversed",
        )
        ax.set(
            xlabel="Depth predicted from outside the dip (ppt)",
            ylabel="Observed depth (ppt)",
            xlim=(lo, hi),
            ylim=(lo, hi),
        )
        ax.set_title(
            f"{p} days  ·  {len(rows)} windows",
            loc="left",
            fontsize=13,
            fontweight="bold",
            pad=12,
        )
        ax.text(0.05, 0.92, "Mean loss remaining", fontsize=10, transform=ax.transAxes)
        ax.text(
            0.05,
            0.85,
            f"{1000 * z.mean():.0f} ± {1000 * z.std(ddof=1) / np.sqrt(len(z)):.0f} ppm",
            transform=ax.transAxes,
            color="#aa4708",
            fontsize=13,
            weight="bold",
        )
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.12)
        ax.set_aspect("equal", adjustable="box")
        print(
            rank,
            len(rows),
            "observed",
            round(float(y.mean() * 1000)),
            "model",
            round(float(x.mean() * 1000)),
            "corr",
            float(np.corrcoef(x, y)[0, 1]),
            "remainder",
            round(float(z.mean() * 1000)),
            "injected",
            round(float(column("injected").mean() * 1000)),
        )
    f.tight_layout(pad=1.55)
    f.savefig("twowaves.png", dpi=160)


if __name__ == "__main__":
    run()
