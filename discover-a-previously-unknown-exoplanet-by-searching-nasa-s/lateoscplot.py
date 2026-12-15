"""Light within the masked times and predictions from the rest of each series."""

import matplotlib.pyplot as plt

from lateosc import Path, base, collect, np, prepare, read, tic, write
from latepoolosc import pooled, train


def view(key):
    v = next(r for r in read(base / "latestars.csv") if r["tic"] == key)
    suffix = "" if key == tic else "_" + key
    r = read(base / f"lateosc_input{suffix}.csv")[0]
    for name in v["search"].split():
        collect(name)
    p, e, d = [float(r[k]) for k in ["new_p", "new_e", "d"]]
    peaks = train(v, r)
    model = pooled(peaks, 27)
    a = []
    for name in v["search"].split():
        t, y = prepare(name)
        phase = (t - e + p / 2) % p - p / 2
        vis = abs(phase) > 1.1 * d
        z, _ = model(name, t, y, vis)
        # Display the corrected light and model with a common origin for each sector.
        a.append(
            np.column_stack([phase * 1440, y[:, 0] - np.median(y[vis, 0]), z[:, 0]])
        )
    x, y, z = np.vstack(a).T
    out = []
    for center in np.arange(-140, 141, 4):
        take = (x >= center - 2) & (x < center + 2)
        out.append(
            dict(
                tic=key,
                mask=d * 1440 * 1.1,
                minutes=center,
                n=sum(take),
                obs=y[take].mean(),
                fit=z[take].mean(),
                res=(y[take] - z[take]).mean(),
                sigma=y[take].std(ddof=1) / np.sqrt(sum(take)),
            )
        )
    return out


if __name__ == "__main__":
    Path("compact109").mkdir(exist_ok=True)
    allrows = []
    fig, axes = plt.subplots(2, 1, figsize=(10.2, 6.4), dpi=144, sharex=True)
    fig.subplots_adjust(left=0.092, right=0.96, top=0.785, bottom=0.196, hspace=0.42)
    fig.text(
        0.09,
        0.922,
        "Can a star’s oscillations imitate a transit?",
        size=20,
        color="#192942",
        weight="bold",
    )
    fig.text(
        0.09,
        0.86,
        "We hid each suspected dip and fitted the oscillations to the surrounding observations.",
        size=11,
        color="#344964",
    )
    for ax, key, ratio in zip(axes, ["67584818", tic], [6, 16]):
        rows = view(key)
        allrows += rows
        x, y, z, w = np.array(
            [[r[k] for k in ["minutes", "obs", "fit", "sigma"]] for r in rows]
        ).T
        mask = rows[0]["mask"]
        ax.axvspan(-mask, mask, color="#f7e8d3", label="Hidden from the fit")
        ax.axhline(0, color="#a8b7c3", lw=0.8)
        ax.plot(x, z / 1000, c="#cf512a", lw=2.3, label="Predicted oscillations")
        ax.errorbar(
            x,
            y / 1000,
            w / 1000,
            c="#1c4d70",
            alpha=0.9,
            ms=3.8,
            fmt="o",
            elinewidth=0.8,
            label="Observed brightness",
        )
        ax.set_title(
            f"TIC {key}    /    Apparent dip every {ratio} oscillations",
            loc="left",
            size=11,
            weight="bold",
            color="#192942",
        )
        ax.set(
            xlim=(-140, 140),
            xticks=np.arange(-120, 121, 40),
            ylabel="Parts per thousand",
        )
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color("#b0bdcc")
        ax.tick_params(labelsize=9, length=0)
    axes[-1].set_xlabel("Minutes from the predicted dip")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        ncol=3,
        loc="lower center",
        frameon=False,
        bbox_to_anchor=(0.5, 0.042),
    )
    fig.text(
        0.09,
        0.024,
        "Four-minute averages in corrected TESS light. Dips were selected from these data before masking.",
        color="#44556c",
        size=9,
    )
    write("lateosc_bins.csv", allrows)
    fig.savefig("lateosc.png")
