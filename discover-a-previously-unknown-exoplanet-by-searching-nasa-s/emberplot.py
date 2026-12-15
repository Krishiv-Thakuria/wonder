"""Plot aperture light at the blind period and the bounded earlier-date solutions."""

import matplotlib.pyplot as plt

from emberbridge import Path, base, checks, control, np, read, retrieve, write


def display(rows, tag):
    f = rows[0]
    name = f.get("file", control)
    ep = float(f["epoch"])
    per = float(f.get("earlier_p", f.get("period", 0)))
    t, y, meta, sha = retrieve(name)
    flux = y[:, 0]
    records = []
    for n in np.unique(np.rint((t - ep) / per)):
        center = ep + n * per
        lo, hi = np.searchsorted(t, [center - 0.025, center + 0.025])
        x = (t[lo:hi] - center) * 1440
        keep = abs(x) > 15
        if min(sum(x < -15), sum(x > 15), sum(abs(x) < 2)) < 10:
            continue
        v = flux[lo:hi]
        A = np.column_stack([np.ones(len(x)), x / 36])
        trend = A @ np.linalg.lstsq(A[keep], v[keep], rcond=None)[0]
        records.append(np.column_stack([x, v / trend * 100 - 100]))
    u, v = np.vstack(records).T
    out = []
    for i in np.arange(-22, 23) * 2 / 3:
        mask = abs(u - i) < 1.0 / 3
        out.append(
            dict(
                sector=tag,
                t_min=i,
                n=sum(mask),
                change=v[mask].mean(),
                error=v[mask].std(ddof=1) / np.sqrt(sum(mask)),
            )
        )
    return out, sha


def get(label):
    path = Path(label)
    return read(path if path.exists() else base / label)


if __name__ == "__main__":
    First = get("embercontrol.csv")
    older = get("embercheck.csv")
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.95), dpi=150, sharey=True)
    fig.subplots_adjust(top=0.73, bottom=0.26, left=0.079, right=0.976, wspace=0.1)
    fig.text(
        0.078,
        0.91,
        "WD 1856+534 b    /    A known planet as a blind test",
        weight="bold",
        size=17,
        color="#192942",
    )
    fig.text(
        0.079,
        0.838,
        "Each point averages 40 seconds of aperture light across transits. Nearby stars dilute the eclipse.",
        size=10.5,
        color="#546576",
    )
    out = []
    for ax, tag, r, color in zip(
        axes,
        [79, 40, 41],
        [First, *[[x for x in older if x["file"] == name] for name in checks]],
        ["#295780", "#c44b21", "#c44b21"],
    ):
        rows, sha = display(r, tag)
        print(tag, sha, flush=True)
        out += rows
        t, y, err = np.array(
            [[x[k] for k in ("t_min", "change", "error")] for x in rows]
        ).T
        ax.axhline(0, color="#c9d2db", lw=1.0)
        ax.errorbar(t, y, err, fmt="o", ms=3.5, elinewidth=0.7, color=color)
        ax.set_title(
            ("Search" if tag == 79 else "Earlier check") + f"   /   Sector {tag}",
            loc="left",
            size=10.5,
            weight="bold",
            color=color,
        )
        ax.set(xlim=(-15.8, 15.8), xticks=[-12, -6, 0, 6, 12])
        ax.tick_params(labelsize=9, length=0)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color("#acb8c2")
    axes[0].set_ylabel("Aperture flux change (%)")
    axes[1].set_xlabel("Minutes from predicted midpoint")
    fig.text(
        0.079,
        0.059,
        "The blind search used no catalog period. Each earlier sector allowed a small correction to that period.\nError bars show the standard error of the measured light in each bin.",
        size=9,
        color="#53687a",
    )
    write("emberbins.csv", out)
    fig.savefig("emberplot.png")
