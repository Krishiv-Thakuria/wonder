"""Check and visualize the contrasting CM Dra predictions for January 8, 2027."""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import csv


def run():
    f = Path("cmjan.csv")
    if not f.is_file():
        f = Path(__file__).with_name(f.name)
    a = list(csv.DictReader(f.open()))
    x = np.array([int(v["pst_min"]) for v in a])
    names = list(a[0])[6:]
    z = np.array([[float(v[k]) for v in a] for k in names])
    alt = np.array([float(v["alt"]) for v in a])
    sun = np.array([float(v["sun"]) for v in a])
    assert len(names) == 17 and all(v["clear"] == "1" for v in a)
    assert np.array_equal(x[z[:12].min(0) >= 700], np.arange(220, 243))
    assert z[:, 322:].max() == 0.0 and np.all(sun[322:352] < -18)
    print("PST minutes with 12-way overlap", x[z[:12].min(0) >= 700][[0, -1]])
    print("Midpoint predictions in ppm", np.round(z[:, 231]).astype(int))
    print("Elevation", alt[220], alt[242], "Sun at 05:50", sun[350])
    ink = "#162e46"
    green = "#00746d"
    rust = "#b65320"
    purple = "#7754a0"
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.labelcolor": ink,
        }
    )
    fig = plt.figure(figsize=(11.6, 6.45), facecolor="#fbfaf6")
    ax = fig.add_axes([0.11, 0.30, 0.84, 0.39])
    ax.set_facecolor("none")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xlim(120, 360)
    ax.set_ylim(-0.19, 0.024)
    ax.set_yticks([0, -0.05, -0.10, -0.15], ["0", "−0.05", "−0.10", "−0.15"])
    ax.set_ylabel("Change in brightness (%)", labelpad=10)
    ax.set_xticks(
        np.arange(120, 361, 30),
        [f"{j // 60}:{j % 60:02d}" for j in range(120, 361, 30)],
    )
    ax.grid(axis="y", color="#d7e0e1", linewidth=0.8, zorder=1)
    ax.tick_params(length=0, pad=7)
    ax.axvspan(220, 242, color="#f7e5b8", lw=0, zorder=0)
    ax.axvspan(325, 350, color="#e0ecea", lw=0, zorder=0)
    for i, y in enumerate(z[:12]):
        ax.plot(x, -y / 10000, color=green, lw=1.5, alpha=0.65)
    for i, y in enumerate(z[12:16]):
        ax.plot(x, -y / 10000, color=purple, ls=(0, (4, 3)), lw=1.6, alpha=0.84)
    ax.plot(x, -z[-1] / 10000, color=rust, lw=1.8)
    ax.text(
        231,
        0.014,
        "3:40–4:02",
        color="#875710",
        ha="center",
        va="center",
        weight="bold",
        fontsize=10,
    )
    ax.text(
        337.5,
        0.014,
        "5:25–5:50",
        color="#205f55",
        ha="center",
        va="center",
        weight="bold",
        fontsize=10,
    )
    fig.text(
        0.051,
        0.918,
        "CM DRACONIS     /     PREDICTION     /     JANUARY 8, 2027",
        fontsize=10,
        weight="bold",
        color=green,
    )
    fig.text(
        0.051,
        0.84,
        "A morning test for a possible planet around two stars",
        fontsize=20,
        weight="bold",
    )
    fig.text(0.051, 0.768, "12 simpler paths", color=green, fontsize=11, weight="bold")
    fig.text(
        0.285,
        0.768,
        "4 flexible paths  – – –",
        color=purple,
        fontsize=11,
        weight="bold",
    )
    fig.text(0.565, 0.768, "Original path", color=rust, fontsize=11, weight="bold")
    fig.text(0.945, 0.768, "Berkeley  /  PST", ha="right", fontsize=11, weight="bold")
    ax.set_xlabel("Local time before sunrise (a.m.)", labelpad=10)
    fig.text(
        0.051,
        0.120,
        "Gold marks the shared dip in all 12 simpler paths. Two flexible paths predict no dip during this interval.",
        size=11,
        weight="bold",
    )
    fig.text(
        0.051,
        0.068,
        "Green marks a possible comparison interval. All curves are forecasts based on NASA TESS photometry.",
        size=10,
        color="#4a6274",
    )
    fig.savefig("cmjan.png", dpi=146)


if __name__ == "__main__":
    run()
