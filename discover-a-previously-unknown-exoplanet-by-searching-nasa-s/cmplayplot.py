"""Plot the injection comparison after training anew on 16 visits each time."""

from cmplayfit import dates, np, source, write
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot(parts, save, expected=256):
    y = np.array([float(r["gain"]) for r in parts]).reshape(-1, len(dates))
    assert y.shape == (1 + expected, len(dates))
    assert all(
        [
            int(r["sector"]) == dates[k % 17] and int(r["run"]) == k // 17
            for k, r in enumerate(parts)
        ]
    )
    truth, sim = y[0], y[1:]
    lo, med, hi = np.percentile(sim, [5, 50, 95], axis=0)
    sorted_y = np.sort(y, axis=1)[:, :2]
    w = sorted_y[0]
    x, z = sorted_y[1:].T
    joint = (x <= w[0]) & (z <= w[1])
    summaries = []
    for i, s in enumerate(dates):
        a = sim[:, i]
        draws = {r["shift"] for r in parts[17 + i :: 17]}
        summaries.append(
            dict(
                sector=s,
                actual=truth[i],
                donors=len(draws),
                p05=lo[i],
                median=med[i],
                p95=hi[i],
                negative=sum(a < 0),
                as_low=sum(a <= truth[i]),
                worst=sum(a == x),
            )
        )
    if expected == 256:
        write("cmplayvisits.csv", summaries)
    print(
        "as low",
        [(r["sector"], r["as_low"], r["donors"]) for r in summaries],
        flush=True,
    )
    paper = "#f8f9f8"
    ink = "#173342"
    muted = "#557180"
    blue = "#146697"
    red = "#bc5424"
    lt = "#bad6de"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "xtick.color": muted,
            "ytick.color": muted,
            "font.family": "DejaVu Sans",
            "axes.labelcolor": ink,
        }
    )
    fig = plt.figure(figsize=(13.2, 7.1), facecolor=paper)
    a = fig.add_axes([0.084, 0.18, 0.408, 0.555])
    b = fig.add_axes([0.60, 0.18, 0.35, 0.555])
    for ax in (a, b):
        ax.set_facecolor(paper)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
    fig.text(
        0.052,
        0.938,
        "CM DRACONIS     /     ORBIT PREDICTIONS",
        fontsize=10,
        color=blue,
        weight="bold",
    )
    fig.text(
        0.052,
        0.866,
        "Could stellar variability hide two pairs of transits?",
        fontsize=23,
        weight="bold",
    )
    fig.text(
        0.052,
        0.813,
        "Each trial puts one orbit into real TESS light curves, then predicts each of 17 visits from the other 16.",
        fontsize=12,
        color=muted,
    )
    a.set_title(
        "Prediction gain by TESS sector",
        loc="left",
        fontweight="bold",
        pad=13,
        fontsize=13,
    )
    j = np.arange(len(dates))
    for u in [3.5, 8.5]:
        a.axhline(u, lw=1, c="#dee6e7", zorder=-3)
    a.axvline(0, lw=1, color=muted, zorder=-1)
    a.hlines(j, lo, hi, color=lt, lw=5, zorder=1)
    a.scatter(med, j, color=muted, s=46, marker="|", linewidths=1.5, zorder=2)
    a.scatter(
        truth,
        j,
        c=np.where(truth < 0, red, blue),
        s=42,
        edgecolor=paper,
        linewidth=0.9,
        zorder=3,
    )
    a.set(
        yticks=j,
        yticklabels=dates,
        ylim=(16.8, -0.8),
        xlim=(min(-79, min(lo) - 4), max(115, max(hi) + 3)),
    )
    a.grid(axis="x", color="#e0e8e9", linewidth=0.6)
    a.set_xlabel("Gain over a straight line", labelpad=10)
    b.set_title(
        "Two weakest visits in each trial",
        loc="left",
        fontweight="bold",
        pad=13,
        fontsize=13,
    )
    left = min(-89, x.min() - 4)
    bottom = min(-54, z.min() - 5)
    b.set(xlim=(left, 28), ylim=(bottom, 29))
    b.fill_between([left, w[0]], bottom, w[1], color="#f7e8d9")
    b.plot([left, w[0], w[0]], [w[1], w[1], bottom], ls="--", lw=1, c=red)
    b.grid(color="#e1e8ea", linewidth=0.65)
    b.set_axisbelow(True)
    b.scatter(x[~joint], z[~joint], c=blue, s=22, alpha=0.55, linewidth=0)
    b.scatter(x[joint], z[joint], c=red, s=30, edgecolor=paper, lw=0.4)
    b.scatter(*w, color=ink, s=95, marker="D", edgecolor=paper, lw=1.2, zorder=5)
    b.annotate(
        "Observed pair",
        xy=w,
        xytext=(13, 4),
        textcoords="offset points",
        fontsize=10,
        weight="bold",
    )
    b.text(
        0.56,
        0.12,
        f"{sum(joint)} of {expected} trials",
        color=red,
        fontsize=13,
        weight="bold",
        transform=b.transAxes,
    )
    b.text(
        0.56,
        0.064,
        "as low on both measures",
        color=red,
        transform=b.transAxes,
        bbox=dict(facecolor=paper, pad=1, edgecolor="none"),
    )
    b.set_xlabel("Lowest gain", labelpad=10)
    b.set_ylabel("Second-lowest gain", labelpad=8)
    fig.text(
        0.052,
        0.060,
        "Dots at left show the observations. Bars span the middle 90% of simulated gains, with a tick at the median.",
        fontsize=10,
        color=muted,
    )
    fig.text(
        0.052,
        0.026,
        "Negative gains mean the predicted transit makes the fit worse. The trials reuse noise from a small number of dates.",
        fontsize=10,
        color=muted,
    )
    fig.savefig(save, dpi=134, facecolor=paper)
    plt.close(fig)


if __name__ == "__main__":
    plot(source("cmplayparts.csv"), "cmplay.png")
