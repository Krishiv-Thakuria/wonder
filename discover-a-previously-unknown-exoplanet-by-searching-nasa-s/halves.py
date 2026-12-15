"""A paired test for dips synchronized to two repetitions of a stellar signal."""

import matplotlib.pyplot as plt
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from compact109 import collect as regular
from emberbridge import Path, base, np, read, retrieve, write
from lateprofile import prepare, sector


def windows(t, y, center, d):
    a = np.searchsorted(t, [center - 2.25 * d, center + 2.25 * d])
    u = (t[a[0] : a[1]] - center) / d
    v = y[a[0] : a[1]]
    x = np.column_stack([np.ones(len(u)), u, -np.clip((0.5 - abs(u)) / 0.18, 0.0, 1.0)])
    count = d / np.median(np.diff(t))
    if min(sum(u < -0.75), sum(u > 0.75), sum(abs(u) < 0.4)) < count * 0.55:
        return
    solution = np.linalg.lstsq(x, v, rcond=None)[0]
    err = v - x @ solution
    sig = 1.4826 * np.median(abs(err - np.median(err, axis=0)), axis=0)
    use = (abs(err) < 6 * sig).all(1)
    if np.sum(use) < count * 2.5:
        return
    return np.linalg.lstsq(x[use], v[use], rcond=None)[0][-1]


def data(r):
    if r["cadence"] == "20":
        t, y, _, sha = retrieve(r["file"])
        assert r["sha"] == sha
        yield (
            sector(r["file"]),
            t,
            1.0e6 * (y[:, ::-1] / np.median(y, axis=0)[::-1] - 1),
        )
    else:
        Path("compact109").mkdir(exist_ok=True)
        for name in r["file"].split():
            regular(name)
            yield sector(name), *prepare(name)


def compare(r, ax):
    p, e, d = [float(r[k]) for k in ("period", "epoch", "duration")]
    k = r["tic"]
    records = []
    freq = []
    view = []
    for s, t, y in data(r):
        x = (t - e + p / 2) % p / p - 0.5
        # Evaluate the frequency of the nearby variation outside the dip.
        mask = abs(x) * p > 1.1 * d
        fit = LombScargle(t[mask], y[mask, 0])
        q = minimize_scalar(
            lambda f: -fit.power(f, method="cython"),
            method="bounded",
            bounds=(2 / p - 0.48 / np.ptp(t), 2 / p + 0.48 / np.ptp(t)),
        )
        freq.append(
            dict(
                tic=k,
                sector=s,
                rate=q.x,
                period_h=24 / q.x,
                ratio=p * q.x,
                power=-q.fun,
            )
        )
        view.append(np.column_stack([x, y[:, 0]]))
        for n in np.unique(np.rint((t - e) / p)):
            a = windows(t, y, e + n * p, d)
            b = windows(t, y, e + (n + 0.5) * p, d)
            if a is not None and b is not None:
                records.append(
                    dict(
                        tic=k,
                        sector=s,
                        n=int(n),
                        first=a[0],
                        twin=b[0],
                        diff=a[0] - b[0],
                        first_raw=a[1],
                        twin_raw=b[1],
                        diff_raw=a[1] - b[1],
                    )
                )
    x, y = np.vstack(view).T
    for j, (color, lab) in enumerate(
        [("#276588", "Selected dip"), ("#dc6528", "Half a period later")]
    ):
        phase = (x - j * 0.5 + 0.5) % 1 - 0.5
        edges = np.linspace(-0.25, 0.25, 49)
        center = (edges[1:] + edges[:-1]) / 2
        vals = [y[(phase >= l) & (phase < h)] for l, h in zip(edges, edges[1:])]
        ax.plot(
            center,
            np.array([np.median(w) for w in vals]) / 1000,
            lw=2,
            ls="--" if j else "-",
            color=color,
            label=lab,
        )
    ax.axvspan(-0.5 * d / p, 0.5 * d / p, color="#e3e6e9", alpha=0.6, zorder=-1)
    ax.set_title(
        f"TIC {k}    /    {24 * p:.2f} h trial period",
        loc="left",
        weight="bold",
        size=11,
        color="#1d3247",
    )
    ax.set_xlabel("Fraction of trial period from dip")
    ax.set_xlim(-0.25, 0.25)
    ax.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
    ax.tick_params(labelsize=9, length=0)
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#acb8c2")
    return records, freq


def report(r, rows):
    out = dict(tic=r["tic"], period=r["period"], n=len(rows))
    # Blocks of four consecutive available pairs within each sector.
    groups = []
    for s in sorted(set(z["sector"] for z in rows)):
        ids = [j for j, z in enumerate(rows) if z["sector"] == s]
        groups += [ids[j : j + 4] for j in range(0, len(ids), 4)]
    for key in ["first", "twin", "diff", "diff_raw"]:
        v = np.array([z[key] for z in rows])
        out[key] = v.mean()
        out[key + "_se"] = np.sqrt(
            sum((v[g] - v.mean()).sum() ** 2 for g in groups)
            * len(groups)
            / (len(groups) - 1)
        ) / len(v)
    print(out, flush=True)
    return out


if __name__ == "__main__":
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), dpi=150)
    fig.subplots_adjust(left=0.094, right=0.965, top=0.737, bottom=0.264, wspace=0.24)
    fig.text(
        0.094,
        0.91,
        "Does the same dip occur halfway through the orbit?",
        weight="bold",
        size=16,
        color="#192942",
    )
    fig.text(
        0.095,
        0.838,
        "Recent TESS observations folded at the apparent transit periods",
        size=10.5,
        color="#546576",
    )
    summary = []
    allrows = []
    rates = []
    for r, ax in zip(read(base / "halves_input.csv"), axes):
        rows, freq = compare(r, ax)
        summary.append(report(r, rows))
        allrows += rows
        rates += freq
    axes[0].set_ylabel("Flux change (parts per thousand)")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.06),
        ncol=2,
    )
    fig.text(
        0.094,
        0.040,
        "Shading marks the trial transit width. Curves show median corrected light in phase bins.",
        size=9,
        color="#546576",
    )
    fig.savefig("halves.png")
    write("halves.csv", summary)
    write("halves_sectors.csv", rates)
    write("halves_events.csv", allrows)
