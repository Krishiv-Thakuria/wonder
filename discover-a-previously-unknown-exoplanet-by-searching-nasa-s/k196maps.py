"""Audit target estimates and plot the directional Kepler response surface."""

import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np


def read(file):
    f = Path(file)
    if not f.is_file():
        f = Path(__file__).with_name(file)
    with f.open() as fp:
        return list(csv.DictReader(fp))


def run():
    loc = read("k196location.csv")
    events = read("k196events.csv")
    grid = read("k196maps.csv")
    fig, axs = plt.subplots(2, 4, figsize=(11.2, 6.45), facecolor="#fcfbf8")
    fig.subplots_adjust(
        top=0.797, left=0.10, right=0.966, bottom=0.199, hspace=0.14, wspace=0.12
    )
    for j, how in enumerate(["linear", "point"]):
        for i, name in enumerate(["b", "c", "d", "trial"]):
            a = [
                r
                for r in loc
                if r["name"] == name and r["how"] == how and r["group"] == "both"
            ]
            main = next(r for r in a if r["shift"] == "0")
            parts = [r for r in events if r["name"] == name and r["how"] == how]
            amp = sum(float(v["num"]) for v in parts) / sum(
                float(v["den"]) for v in parts
            )
            assert np.isclose(amp, float(main["amp"]))
            score = float(main["score"])
            vals = [v for v in grid if v["name"] == name and v["how"] == how]
            x, y, z = np.array(
                [[float(v[k]) for k in ["x", "y", "power"]] for v in vals]
            ).T
            peak = z.argmax()
            assert np.allclose(
                [x[peak], y[peak], z[peak]],
                [float(main[f]) for f in ["east", "north", "peak"]],
            )
            print(
                how,
                name,
                len(parts),
                round(amp, 1),
                round(score, 2),
                x[peak],
                y[peak],
                round(z[peak] - float(main["target"]), 2),
            )
            if name == "trial":
                ctrl = [float(r["score"]) for r in a if r["shift"] != "0"]
                print(
                    "controls",
                    len(ctrl),
                    round(max(ctrl), 2),
                    round(float(np.std(ctrl)), 2),
                    "at least as high",
                    sum(v >= score for v in ctrl),
                )
            ax = axs[j, i]
            ax.imshow(
                (z / z.max()).reshape(41, 41),
                origin="lower",
                extent=(-4.1, 4.1, -4.1, 4.1),
                vmin=0,
                vmax=1,
                cmap="viridis",
            )
            ax.plot(0, 0, marker="+", ms=15, mew=1.8, color="white")
            ax.plot(x[peak], y[peak], "o", mfc="none", ms=13, mec="#ff762c", mew=2)
            if j == 0:
                ax.set_title(
                    "Kepler-196 " + name if i < 3 else "22.916-day trial",
                    fontsize=12,
                    weight="bold",
                    color="#173549",
                    pad=9,
                )
            ax.set_xticks([-3, 0, 3])
            ax.set_yticks([-3, 0, 3])
            ax.tick_params(
                length=0, pad=4, colors="#314858", labelbottom=j == 1, labelleft=i == 0
            )
            if i == 0:
                ax.set_ylabel(
                    "Local line" if j == 0 else "Line + pointing",
                    weight="bold",
                    color="#173549",
                )
            for spine in ax.spines.values():
                spine.set_visible(False)
    fig.text(
        0.065,
        0.920,
        "Where does Kepler-196 lose light?",
        fontsize=21,
        weight="bold",
        color="#173549",
    )
    fig.text(
        0.065,
        0.86,
        "The white cross marks the star’s fitted center. The orange ring marks the strongest response in each panel.",
        fontsize=11,
        color="#314858",
    )
    fig.text(
        0.53,
        0.095,
        "Arcseconds east (horizontal) and north (vertical)",
        ha="center",
        fontsize=11,
        weight="bold",
        color="#173549",
    )
    fig.text(
        0.065,
        0.035,
        "NASA Kepler   /   Each panel is scaled to its own maximum. Colors show relative fit strength.",
        fontsize=9,
        color="#496371",
    )
    fig.savefig("k196maps.png", dpi=135)


if __name__ == "__main__":
    run()
