"""Check the sign of paired flux changes in the reference-subtracted images.
The science zero point is used as a relative scale. No absolute depth calibration.
"""

from scipy.stats import binomtest, spearmanr
from zfake import targets, filename, read, base, np, fits, Path, point, write


def fit(r, v):
    f = r["filefracday"]
    a, h = fits.getdata(Path("sub1438") / (f + ".fits"), header=True)
    i, j = np.indices(a.shape)
    x, y = j - float(v["x"]), i - float(v["y"])
    prof = point(fits.getdata(filename(f, "diffimgpsf")), x, y)
    ok = (
        (a > float(v["sky"]) - 40 * float(v["sig"]))
        & np.isfinite(a)
        & (np.hypot(x, y) <= 5.0)
    )
    z = a[ok]
    w = prof[ok]
    cols = [w, np.ones(len(w)), x[ok], y[ok], x[ok] ** 2, x[ok] * y[ok], y[ok] ** 2]
    fact = 10 ** (0.4 * (20 - h["MAGZP"]))

    def amp(n):
        return np.linalg.lstsq(np.stack(cols[:n], axis=1), z, rcond=None)[0][0] * fact

    return [amp(n) for n in [2, 4, 7]], np.sum(w * w) / np.sum(prof * prof), h["DBRCID"]


def run():
    status = {
        v["file"]: v for v in read(base / "zpair_status.csv") if v["tag"] == "1438"
    }
    science = {v["filefracday"]: v for v in read(base / "ground1438.csv")}
    rows = targets()
    out = []
    for t, c in zip(rows[::2], rows[1::2]):
        assert t["role"] == "test" and c["role"] == "control" and c["pair"] == t["pair"]
        a, b = [r["filefracday"] for r in (t, c)]
        if not all(int(status[j]["clear"]) for j in [a, b]):
            continue
        x, u, r = fit(t, status[a])
        y, v, s = fit(c, status[b])
        assert r == s
        out.append(
            dict(
                pair=t["pair"],
                test=a,
                control=b,
                band=t["filtercode"],
                min_psf2=min(u, v),
                science=float(science[b]["nominal"]) - float(science[a]["nominal"]),
                constant=y[0] - x[0],
                plane=y[1] - x[1],
                quadratic=y[2] - x[2],
            )
        )
    write("zsign.csv", out)
    for name in ["science", "constant", "plane", "quadratic"]:
        loss = np.array([v[name] for v in out])
        n = sum(loss > 0)
        print(
            name,
            len(loss),
            n,
            np.round(np.quantile(loss, [0.1, 0.5, 0.9]), 3),
            round(binomtest(n, len(loss), alternative="greater").pvalue, 3),
            round(spearmanr(loss, [v["science"] for v in out]).statistic, 3),
        )


if __name__ == "__main__":
    run()
