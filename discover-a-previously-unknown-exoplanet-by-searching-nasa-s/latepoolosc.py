"""Pool the out-of-window observations to identify weak oscillations."""

from scipy.signal import find_peaks

from lateosc import (
    LombScargle,
    Path,
    base,
    collect,
    evaluate,
    minimize_scalar,
    np,
    prepare,
    read,
    tic,
    write,
)


def train(v, r):
    p, e, d = [float(r[k]) for k in ["new_p", "new_e", "d"]]
    data = []
    for name in v["search"].split():
        t, y = prepare(name)
        off = abs((t - e + p / 2) % p - p / 2) / d
        good = off > 1.1
        x = t[good]
        x = x - np.mean(x)
        a = np.column_stack([np.ones(len(x)), x])
        data.append(
            np.column_stack(
                [
                    t[good],
                    y[good, 0] - a @ np.linalg.lstsq(a, y[good, 0], rcond=None)[0],
                ]
            )
        )
    u, z = np.vstack(data).T
    ls = LombScargle(u, z)
    f, q = ls.autopower(
        minimum_frequency=3.0,
        maximum_frequency=135.0,
        samples_per_peak=7,
        method="fast",
    )
    # Find peaks separated by at least ~1/sector in frequency. Allow
    # independent amplitudes and phases for each sector afterwards.
    j = find_peaks(q, distance=int(np.ceil(0.038 / (f[1] - f[0]))))[0]
    top = j[np.argsort(q[j])[::-1][:32]]
    peaks = []
    for k in top:
        best = f[k]
        sol = minimize_scalar(
            lambda x: -ls.power(x, method="cython"),
            bounds=(best - 0.003, best + 0.003),
            method="bounded",
        )
        gain = -sol.fun * 0.5 * len(u)
        if gain > 12:
            peaks.append((sol.x, gain))
    return peaks


def pooled(peaks, cut):
    def fit(name, t, y, mask):
        u = t - np.mean(t[mask])
        kept = [(f, g) for f, g in peaks if g >= cut]
        A = np.column_stack(
            [
                np.ones(len(u)),
                u / 13,
                *[fn(2 * np.pi * f * u) for f, g in kept for fn in [np.cos, np.sin]],
            ]
        )
        beta = np.linalg.lstsq(A[mask], y[mask], rcond=None)[0]
        model = A[:, 2:] @ beta[2:]
        modes = [
            (f, np.hypot(*beta[2 * j + 2 : 2 * j + 4, 0]), g)
            for j, (f, g) in enumerate(kept)
        ]
        return model, modes

    return fit


if __name__ == "__main__":
    import sys

    target = sys.argv[1] if len(sys.argv) > 1 else tic
    assert target.isdigit()
    Path("compact109").mkdir(exist_ok=True)
    suffix = "" if target == tic else "_" + target
    v = next(r for r in read(base / "latestars.csv") if r["tic"] == target)
    for f in v["search"].split():
        collect(f)
    here = Path(f"latework/{target}.csv")
    rows = read(here if here.exists() else base / f"lateosc_input{suffix}.csv")
    out = []
    modes = []
    stats = []
    for r in rows:
        if int(r["rank"]) > 3:
            continue
        peaks = train(v, r)
        for cut in [27, 18, 12]:
            x, y, z = evaluate(v, r, pooled(peaks, cut))
            out.append(dict(cut=cut, **x))
            modes.extend(dict(cut=cut, **m) for m in y)
            stats.extend(dict(cut=cut, **m) for m in z)
        write(f"latepoolosc{suffix}.csv", out)
        write(f"latepoolosc_modes{suffix}.csv", modes)
        write(f"latepoolosc_sectors{suffix}.csv", stats)
