"""Fixed predictions from two-epoch unrestricted searches, scored on the omitted era."""

from direct1438 import np, Path, names, write
import csv


def data():
    fs = sorted(names())
    rows = []
    for f in fs:
        a = np.load("ap" + f.split("-")[1] + ".npy")
        sector = int(f.split("-")[1][1:])
        rows.append(np.column_stack([a, np.full(len(a), sector)]))
    return np.vstack(rows)


def check(a, r):
    p, e, d, sign = [float(r[k]) for k in ["period", "epoch", "width", "sign"]]
    t, y, s, sector = a.T
    x = abs((t - e + p / 2) % p - p / 2)
    on = x < d / 2
    weight = 1 / s**2
    w = weight[on].sum()
    total = weight.sum()
    delta = (y @ weight / total - (weight[on] @ y[on]) / w) * sign
    score = delta * np.sqrt(w / (1 - w / total))
    cycles = np.rint((t - e) / p)
    test = []
    for n in np.unique(cycles[on]):
        m = (cycles == n) & (x < 2 * d)
        core = on[m]
        wing = x[m] > d * 0.75
        if sum(core) < 0.45 * d * 144 or sum(wing) < 1.0 * d * 144:
            continue
        test.append(sign * (y[m][wing].mean() - y[m][core].mean()))
    q = np.array(test)
    if len(q) < 3:
        return [score, delta, len(q), 0, np.nan, np.nan, np.nan]
    return [
        score,
        delta,
        len(q),
        sum(q > 0),
        q.mean(),
        q.std(ddof=1) / len(q) ** 0.5,
        (sum(q) - q.max()) / (len(q) - 1),
    ]


def main():
    a = data()
    out = []
    for i, m in enumerate(
        [a[:, 3] < 27, (a[:, 3] >= 27) & (a[:, 3] < 70), a[:, 3] >= 70]
    ):
        path = Path(f"direct1438_omit{i}.csv")
        if not path.exists():
            continue
        table = list(csv.DictReader(path.open()))
        for sign in ["1", "-1"]:
            for rank, r in enumerate([v for v in table if v["sign"] == sign], 1):
                vals = check(a[m], r)
                if rank <= 2 or abs(float(r["period"]) - 2.461786) < 0.0001:
                    print(i, sign, rank, r["period"], np.round(vals, 2), flush=True)
                out.append(
                    dict(
                        omitted=i,
                        rank=rank,
                        **r,
                        **dict(
                            zip(
                                [
                                    "held_score",
                                    "held_depth",
                                    "usable",
                                    "positive",
                                    "local_depth",
                                    "se",
                                    "drop",
                                ],
                                vals,
                            )
                        ),
                    )
                )
    write("eras1438.csv", out)


if __name__ == "__main__":
    main()
