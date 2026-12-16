"""A gap-aware high pass for Kepler. Project out cubics on the available timestamps."""

from scipy.ndimage import correlate1d
from scipy.stats import median_abs_deviation as mad
from sunrise import readcurve, mask, np, exposure
from raysearch import source, search, controls, read, write, time, Path, sys


def clean(t, y, targets):
    # Define time within one quarter on the exposure lattice. Center
    # every regression at its own timestamp. Require both shoulders.
    u = mask(t, targets)
    if sum(u) < 130:
        return None
    t = t[u]
    y = (y[u] / np.median(y[u], axis=0) - 1) * 1.0e6
    j = np.rint((t - t[0]) / exposure).astype(int)
    assert np.all(np.diff(j) > 0)
    x = np.arange(-41, 42) / 12.0
    kernel = np.exp(-0.5 * x * x)
    n = j[-1] + 1
    use = np.ones(len(j), bool)
    # Weighted normal equations. Entries depend on powers of lag, even
    # for arbitrary missing samples. Only solve well-covered windows.
    for rep in range(3):
        a = np.zeros((n, 3))
        a[j[use]] = np.column_stack([np.ones(use.sum()), y[use]])

        def conv(v, k):
            return correlate1d(v, k, mode="constant", axis=0)[j]

        p = np.array([conv(a[:, 0], kernel * x**r) for r in range(7)]).T
        keep = (
            (p[:, 0] > 11)
            & (conv(a[:, 0], kernel * (x < -0.4)) > 2.2)
            & (conv(a[:, 0], kernel * (x > 0.4)) > 2.2)
        )
        if sum(keep) < 80:
            return None
        A = p[keep][:, np.add.outer(np.arange(4), np.arange(4))]
        B = np.stack([conv(a[:, 1:], kernel * x**r)[keep] for r in range(4)], axis=1)
        model = np.linalg.solve(A, B)[:, 0, :]
        z = y[keep] - model
        s = mad(z, axis=0, scale="normal")
        # Keep the original unsmoothed flux for the final residual.
        use = np.ones(len(t), bool)
        use[keep] = (abs(z) < 4 * s).all(1)
    return t[keep], z, s


def curves(files, targets):
    out = []
    for v in files:
        h = clean(*readcurve(v), targets)
        if h is not None:
            out.append((int(v["q"]), *h))
    return out


def simulate():
    t = np.arange(810) * exposure
    x = t - 8
    f = 1.0e5 + 4 * x**3 + 7 * x**2 - 14 * x
    j = ~(((x > 2.1) & (x < 2.6)) | ((x > -4.2) & (x < -4.1)))
    # Weak sinusoid avoids a vanishing scale in the robust fit.
    f += 1.0e-4 * np.sin(30 * x)
    a, z, s = clean(t[j], np.column_stack([f[j], 2 * f[j]]), [])
    assert len(a) > 650 and abs(z).max() < 0.005
    print("cubic test", len(a), abs(z).max())


def control():
    simulate()
    out = []
    for i, (k, c, files, m) in enumerate(controls()):
        a = curves([v for j, v in enumerate(files) if j % 3 != 1], m)
        pred = search(k, a, m, float(c["rho"]))
        p, e = [float(c[key]) for key in ["p", "t"]]
        for v in pred:
            hit = (
                v["sign"] == 1
                and abs(v["p"] / p - 1) < 0.0008
                and abs((v["e"] - e + p / 2) % p - p / 2) < float(c["dur"]) / 24
            )
            out.append(dict(**v, name=c["name"], truth=p, ppm=c["depth"], hit=int(hit)))
        print(
            i,
            k,
            c["name"],
            round(pred[0]["stat"], 2),
            [v["rank"] for v in out if v["kic"] == k and v["hit"]],
            flush=True,
        )
    write("curvecontrols.csv", out)


def main(group, watch):
    targets = [r for r in source("dawnplan.csv") if int(r["group"]) == group]
    masks = source("dawnmasks.csv")
    assert targets
    stem = f"dawn{group:02}_"
    path = Path(f"curve{group:02}_search")
    path.mkdir(exist_ok=True)
    while True:
        index = source(stem + "index.csv")
        train = source(stem + "train.csv")
        assert all(r["sample"] == "train" for r in train)
        results = []
        waiting = []
        for i, target in enumerate(targets):
            k = target["kic"]
            files = [r for r in index if r["kic"] == k]
            if files and len(files) < 9:
                continue
            ready = [r for r in train if r["kic"] == k]
            if not files or {r["name"] for r in files if r["sample"] == "train"} != {
                r["name"] for r in ready
            }:
                waiting.append(k)
                continue
            out = path / (k + ".csv")
            if not out.exists():
                known = [r for r in masks if r["kic"] == k]
                a = curves(ready, known)
                pred = search(k, a, known, float(target["rho"]))
                write(out, pred)
                print(
                    i,
                    k,
                    round(max(v["stat"] for v in pred), 2),
                    round(pred[0]["p"], 6),
                    flush=True,
                )
            results.extend(read(out))
        if not waiting:
            assert len({r["kic"] for r in results}) * 8 == len(results)
            write(f"curve{group:02}_pred.csv", results)
            print("complete", group, len(results), flush=True)
            break
        if not watch:
            raise RuntimeError(waiting)
        time.sleep(40)


if __name__ == "__main__":
    if sys.argv[1] == "control":
        control()
    else:
        main(int(sys.argv[1]), "--watch" in sys.argv)
