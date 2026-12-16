"""Break the 20-second survey score into left- and right-reference tests."""

from emberharmonic import base, read, profile, day, np, locate, write, retrieve
from scipy.stats import median_abs_deviation as mad


def one(t, y, r):
    width, j = locate(t, r)
    idx = np.rint((t - t[0]) * day).astype(int)
    z, _, dep, ok = profile(t, y, width)
    obs = np.zeros((len(z), 3))
    np.add.at(obs, idx, np.c_[np.ones(len(t)), y])
    cs = np.vstack((np.zeros(3), np.cumsum(obs, axis=0)))

    def avg(offset):
        a = np.arange(len(z)) - width // 2 + offset
        v = cs[np.clip(a + width, 0, len(z))] - cs[np.clip(a, 0, len(z))]
        return v[:, 1:] / v[:, :1].clip(1)

    c = avg(0)
    l = avg(-round(1.3 * width))
    h = avg(round(1.3 * width))
    use = j[(j >= 0) & (j < len(z))]
    use = use[ok[use]]

    def norm(x):
        return np.clip(
            (x[use] - np.median(x[ok], axis=0)) / mad(x[ok], axis=0, scale="normal"),
            -8,
            8,
        ).mean(1)

    def score(q):
        return min(
            sum(q) / np.sqrt(len(q)), (sum(q) - max(q)) / np.sqrt(len(q) - 1) + 1.4
        )

    left, right = norm(l - c), norm(h - c)
    assert abs(score(z[use]) - float(r["score"])) < 1e-6
    result = []
    for i, a in enumerate(use):
        result.append(
            dict(
                tic=r["tic"],
                btjd=t[0] + (a - 0.5 * (width % 2 == 0)) / day,
                before=l[a, 0],
                center=c[a, 0],
                after=h[a, 0],
                original=z[a],
                left=left[i],
                right=right[i],
            )
        )
    print(
        r["tic"],
        len(use),
        "both, left, right",
        np.round([score(q) for q in [z[use], left, right]], 2),
        "paired signs",
        sum((left > 0) & (right > 0)),
        flush=True,
    )
    return result


def run():
    out = []
    bins = []
    for r in read(base / "emberflankinput.csv"):
        t, y, meta, h = retrieve(r["file"])
        assert h == r["sha"]
        out.extend(one(t, y, r))
        p, e = [float(r[k]) for k in ("period", "epoch")]
        phase = np.rint((t - e) / p * 200).astype(int) % 200
        for i in range(200):
            m = phase == i
            if not m.any():
                continue
            bins.append(
                dict(
                    tic=r["tic"],
                    phase=i / 200,
                    n=m.sum(),
                    sap=np.median(y[m, 0]),
                    pdc=np.median(y[m, 1]),
                )
            )
        if r["tic"] == "320323992":
            f = np.array([j["sap"] for j in bins if j["tic"] == r["tic"]])
            ref = np.median(f[np.r_[42:59, 142:159]])
            for k in [0, 100]:
                a = f[(k + np.arange(-40, 41)) % 200]
                low = np.median(a[38:43])
                width = sum(a < (ref + low) * 0.5) * p * 1440 / 200
                print(k, np.round([ref, low, 1 - low / ref, width], 3))
    write("emberflank.csv", out)
    write("emberflankbins.csv", bins)


if __name__ == "__main__":
    run()
