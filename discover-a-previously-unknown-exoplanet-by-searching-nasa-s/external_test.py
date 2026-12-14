"""Predict public non-HARPS velocity data and later HARPS nights using fixed periods."""

from future import *
import csv
from scipy.stats import pearsonr


def nights(d, ins):
    mask = (d["instrument_name"] == ins) & d["drs_qc"].astype(bool)
    if ins.startswith(("HARPS", "ESPRESSO")):
        mask &= d["source_product_file_ext"] == "POSTDRS_A"
    a = np.array([d[k][mask].astype(float) for k in ["rjd", "rv", "rv_err"]]).T
    a = a[np.isfinite(a).all(1) & (a[:, 2] > 0) & (a[:, 2] < 15)]
    if len(a) == 0:
        return np.empty((0, 3))
    a[:, 1] -= np.median(a[:, 1])
    a = a[abs(a[:, 1]) < max(12, 8 * np.median(abs(a[:, 1])))]
    if len(a) == 0:
        return np.empty((0, 3))
    return np.array(
        [
            np.median(a[a[:, 0].astype(int) == j], axis=0)
            for j in np.unique(a[:, 0].astype(int))
        ]
    )


def run(star, p, cut):
    d = fetch(star)
    group = {s: nights(d, s) for s in np.unique(d["instrument_name"])}
    train = []
    test = {}
    for s, a in group.items():
        if s.startswith("HARPS"):
            known = a[:, 0] < cut + 0.5
            if sum(known):
                train.append(
                    np.column_stack([a[known], np.full(sum(known), len(train))])
                )
            a = a[~known]
        if len(a) >= 7 and np.ptp(a[:, 1]) < 100:
            test[s] = a
    if not train:
        return
    t, y, e, g = np.vstack(train).T

    def basis(t):
        phase = 2 * np.pi * (t - 55000) / p
        return np.column_stack([np.sin(phase), np.cos(phase)])

    mat = np.column_stack([basis(t), g == 0, g == 1, t - t.mean()])
    w = 1 / np.hypot(e, 1)
    theta = np.linalg.lstsq(mat * w[:, None], y * w, rcond=None)[0][:2]
    for s, a in test.items():
        u, z, _ = a.T
        pred = basis(u) @ theta
        cols = np.column_stack([np.ones(len(u)), u - u.mean()])
        v = np.column_stack([pred, z])
        x, r = (v - cols @ np.linalg.lstsq(cols, v, rcond=None)[0]).T
        cor = pearsonr(x, r)
        yield [
            star,
            s,
            len(y),
            len(z),
            p,
            np.linalg.norm(theta),
            cor.statistic,
            x @ r / (x @ x),
            np.std(r),
            np.std(r - x),
        ]


if __name__ == "__main__":
    with open("external.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(
            "star instrument training test P K correlation scale rms residual".split()
        )
        for row in csv.DictReader((Path(__file__).parent / "frozen.csv").open()):
            k = row["star"]
            if not Path(k + ".json").exists():
                continue
            for v in run(k, float(row["period"]), float(row["last_rjd"])):
                w.writerow(v)
                print(*v[:4], np.round(v[4:], 4))
