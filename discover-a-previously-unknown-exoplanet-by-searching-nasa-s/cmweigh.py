"""Sector-wise sign tests for CM Dra eclipse timing templates."""

import cmthree as b
from cmthree import np, masses, write


def signs(values):
    v = np.zeros(1)
    for s in values:
        v = np.r_[v + s, v - s]
    return v


def tail(values, positive):
    # exact lower tail from split sum distributions
    a = np.asarray(values, dtype=float)
    if positive:
        a = -a
    n = len(a) // 2
    left = signs(a[:n])
    right = np.sort(signs(a[n:]))
    tol = 1.0e-12 * (1 + np.sum(abs(a)))
    return np.sum(np.searchsorted(right, a.sum() + tol - left, side="right")) / (
        left.size * right.size
    )


def test(name, data, Y, channel="sap", order=1, kind=-1):
    select = np.array([kind in (-1, int(v["kind"])) for v in data])
    data = [v for v, k in zip(data, select) if k]
    sector = np.array([int(v["sector"]) for v in data])
    u = np.unique(sector)
    mask = (u[:, None] == sector[None, :]).astype(float)
    times = np.array([float(v[channel]) for v in data])
    X = b.subtract(data, np.column_stack([times, Y[select]]), order=order)
    y = X[:, 0]
    z = X[:, 1]
    den = mask @ (z * z)
    num = mask @ (y * z)
    amplitude = num.sum() / den.sum()
    leave = (num.sum() - num) / (den.sum() - den)
    individual = num / den
    scatter = ((len(u) - 1) * np.var(leave)) ** 0.5
    summary = dict(
        path=name,
        channel=channel,
        order=order,
        kind=kind,
        n=len(y),
        timing_rms=np.std(y),
        estimate=amplitude,
        jackknife=scatter,
        min_omit=leave.min(),
        max_omit=leave.max(),
        sector_median=np.median(individual),
        sectors_positive=np.sum(individual > 0),
        n_sector=len(u),
    )
    for i, m in enumerate([0.0] + masses):
        model = X[:, i] if i else np.zeros_like(y)
        score = mask @ ((y - model) * z)
        summary["expected" + str(int(m))] = (model @ z) / (z @ z)
        summary["tail" + str(int(m))] = tail(score, m == 0)
    local = [
        dict(
            sector=s,
            n=int(mask[i].sum()),
            amplitude=individual[i],
            frac=den[i] / den.sum(),
            omit=leave[i],
            num=num[i],
            den=den[i],
        )
        for i, s in enumerate(u)
    ]
    return summary, local


def run():
    data = b.sample()
    output = []
    for name, row in b.fits():
        Y = np.column_stack([b.predictions(row, data, m)[:, 2] for m in masses])
        if name == "plane_sap6":
            presets = [
                ("sap", 1, -1),
                ("pdc", 1, -1),
                ("outer", 1, -1),
                ("sap", 0, -1),
                ("sap", 2, -1),
                ("sap", 1, 0),
                ("sap", 1, 1),
            ]
        else:
            presets = [("sap", 1, -1)]
        for k in presets:
            r, local = test(name, data, Y, *k)
            if name == "plane_sap6" and k == presets[0]:
                write("cmweighlocal.csv", local)
            print(
                name,
                *k,
                *[
                    round(r[key], 6)
                    for key in [
                        "estimate",
                        "jackknife",
                        "min_omit",
                        "max_omit",
                        "tail0",
                        "tail6",
                        "tail13",
                        "tail30",
                    ]
                ],
                flush=True,
            )
            output.append(r)
    write("cmweigh.csv", output)


if __name__ == "__main__":
    run()
