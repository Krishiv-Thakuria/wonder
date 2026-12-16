"""Test whether the best displacement of both stars drifts between visits."""

from cmrotate import np, sets, dates, cycles, N, pb, source, write, phase
import matplotlib.pyplot as plt


def collect(key):
    rec = [r for r in source("cmrotategrid.csv") if r["method"] == key]
    assert np.allclose([float(r["offset"]) for r in rec], phase)
    return {s: np.array([float(r["s" + str(s)]) for r in rec]) for s in dates}


def profile(key, label, series, visits):
    # Phase at the median visit, interpolated between two adjacent grid cells.
    n = np.array([cycles[s] for s in visits])
    center = int(np.median(n))
    width = max(n) - min(n)
    steps = 2 ** int(np.ceil(np.log2(width * N)))
    out = []
    for d in np.array_split(np.arange(-steps // 2, steps // 2) / steps, steps // 128):
        a = np.zeros((len(d), N))
        for i, s in zip(n, visits):
            index = N * d[:, None] * (i - center) + np.arange(N)
            j = np.floor(index).astype(int)
            r = index - j
            v = series[s]
            a += v[j % N] * (1 - r) + v[(j + 1) % N] * r
        idx = np.argmax(a, axis=1)
        out.append(np.column_stack([d, phase[idx], np.max(a, axis=1)]))
    d, x, f = np.vstack(out).T
    b = f.argmax()
    gain = f[steps // 2]
    far = abs(d) > 0.01
    alt = np.where(far, f, -np.inf).argmax()
    record = dict(
        method=key,
        group=label,
        center=center,
        steps=steps,
        zero_drift=gain,
        best=f[b],
        drift=d[b],
        offset=x[b],
        best_outside=f[alt],
        outside_drift=d[alt],
        outside_offset=x[alt],
    )
    print(
        key,
        label,
        steps,
        *np.round([gain, f[b], d[b], x[b], f[alt], d[alt]], 5),
        flush=True,
    )
    return record, (d, f)


def chart(series, drifts):
    dark = "#1e3245"
    teal = "#006e73"
    coral = "#bf552e"
    fig, axes = plt.subplots(2, 1, figsize=(10.8, 6.4), dpi=160)
    fig.subplots_adjust(top=0.8, bottom=0.12, left=0.092, right=0.97, hspace=0.58)
    fig.text(
        0.07,
        0.926,
        "CM Draconis    /    Where were the stars when the light dipped?",
        color=dark,
        weight="bold",
        size=17,
    )
    fig.text(
        0.07,
        0.865,
        "Seven 2024 visits   ·   Planet path fixed from earlier observations   ·   Higher scores fit better",
        color=dark,
        size=11,
    )
    for ax in axes:
        ax.spines[["right", "top", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#a4b5c2")
        ax.tick_params(length=0, labelcolor=dark, pad=6)
        ax.grid(axis="y", color="#e0eaed", lw=0.7)
        ax.axvline(0, color=dark, lw=1.1, ls=":")
        ax.set_xlim(-0.5, 0.5)
        ax.set_xticks(np.arange(-0.5, 0.51, 0.1))
        ax.set_ylabel("Fit gain", color=dark)
    for key, color, label in [
        ("sap6", teal, "Adjacent cycles subtracted"),
        ("sap0", coral, "Raw aperture light"),
    ]:
        ax = axes[0]
        z = sum(series[key][s] for s in sets["test"])
        ax.plot(phase, z, lw=1.3, color=color, label=label)
        ax.scatter(0, z[N // 2], s=19, color=color, zorder=5)
        u, v = drifts[key]
        axes[1].plot(u, v, lw=1.3, color=color)
        axes[1].scatter(0, v[len(v) // 2], color=color, s=19, zorder=5)
    axes[0].legend(loc="upper left", frameon=False, ncol=1, fontsize=9)
    axes[0].set_xlabel(
        "Offset from the eclipse timing  (fraction of one stellar orbit)",
        color=dark,
        labelpad=7,
    )
    axes[1].set_xlabel(
        "Extra stellar cycles per proposed planetary orbit, allowing any starting offset",
        color=dark,
        labelpad=7,
    )
    fig.savefig("cmbeat.png", facecolor="white")


def main():
    out = []
    series = {}
    drifts = {}
    for key in ["sap6", "sap0"]:
        series[key] = collect(key)
        for label, visits in [
            ("test", sets["test"]),
            ("learn", sets["learn"]),
            ("all", dates),
        ]:
            rec, curve = profile(key, label, series[key], visits)
            out.append(rec)
            if label == "test":
                drifts[key] = curve
    write("cmbeat.csv", out)
    chart(series, drifts)


if __name__ == "__main__":
    main()
