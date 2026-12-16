"""Audit five strong original predictions on training dates using a cubic baseline."""

from raycurve import (
    curves,
    source,
    controls,
    read,
    write,
    np,
    Path,
    readcurve,
    mask,
    sys,
)
from sunrise import series
from suncheck import parts, summarize
import matplotlib.pyplot as plt


def control():
    passed = [
        v
        for v in source("curveheldctrl.csv")
        if v["all_pass"] == "1" and v["hit"] == "0"
    ]
    out = []
    for k, c, files, m in controls():
        rows = [v for v in passed if v["kic"] == k]
        if not rows:
            continue
        a = curves(files[1::3], m + [c])
        for r in rows:
            v = summarize(parts(a, r, int(r["sign"]))[0])
            p, e, d = [float(c[s]) for s in ["p", "t", "dur"]]
            offset = (float(r["e"]) - e + p / 2) % p - p / 2
            out.append(
                dict(
                    kic=k,
                    name=r["name"],
                    sign=r["sign"],
                    ratio=float(r["p"]) / p,
                    offset_hours=offset * 24,
                    hours=d,
                    before=r["stat"],
                    after=v["stat"],
                    n=v["nq"],
                )
            )
    write("curveremove.csv", out)


def run():
    out = []
    files = source("dawn01_train.csv")
    assert all(v["sample"] == "train" for v in files)
    for k in ["7202957", "9489524", "4472818", "7509886", "10000941"]:
        f = Path("ray01_search") / (k + ".csv")
        rows = (
            read(f)
            if f.exists()
            else [v for v in source("ray01_pred.csv") if v["kic"] == k]
        )
        r = max(rows, key=lambda v: float(v["stat"]))
        m = [v for v in source("dawnmasks.csv") if v["kic"] == k]
        train = [v for v in files if v["kic"] == k]
        a = series(train, m)
        b = curves(train, m)
        old, new = [summarize(parts(q, r, int(r["sign"]))[0]) for q in [a, b]]
        np.testing.assert_allclose(old["stat"], float(r["stat"]), rtol=0.00001)
        out.append(
            dict(
                kic=k,
                sign=r["sign"],
                p=r["p"],
                epoch=r["e"],
                width=r["width"],
                before=old["stat"],
                after=new["stat"],
                ppm_before=old["depth"],
                ppm_after=new["depth"],
            )
        )
        if k != "4472818":
            continue
        q = 11
        mid = float(r["e"]) + 6 * float(r["p"])
        v = next(u for u in train if int(u["q"]) == q)
        t, y = readcurve(v)
        u = mask(t, m)
        y = (y[:, 0] / np.median(y[abs(t - mid) < 1.5, 0]) - 1) * 1.0e6

        def points(z):
            _, t, g, _ = next(r for r in z if r[0] == q)
            return dict(zip(t, g[:, 0]))

        g, h = points(a), points(b)
        write(
            "curvezoom.csv",
            [
                dict(
                    kic=k,
                    t=x,
                    delta=(x - mid) * 24,
                    width=float(r["width"]) * 24,
                    flux=w,
                    keep=int(ok),
                    smooth=g.get(x, np.nan),
                    poly=h.get(x, np.nan),
                )
                for x, w, ok in zip(t, y, u)
                if abs(x - mid) < 1.07
            ],
        )
    write("curvegaps.csv", out)


def plot():
    a = source("curvezoom.csv")

    def col(k):
        return np.array([float(r[k]) for r in a])

    fig, ax = plt.subplots(2, 1, figsize=(8.8, 5.35), sharex=True)
    x = col("delta")
    d = col("width")[0] / 2
    for b in ax:
        b.axvspan(-d, d, color="#FAE3D2", zorder=-4)
        b.set_xlim(-20, 20)
        b.spines[:].set_visible(False)
        b.grid(axis="y", color="#E2E8EC")
        b.set_axisbelow(True)
        b.tick_params(length=0, labelsize=9, pad=5)
    ax[0].scatter(x, col("flux"), s=11, color="#17455D")
    ax[0].set_ylabel("Brightness\nchange (ppm)")
    ax[1].scatter(x, col("smooth"), s=17, color="#B34823", label="Smoothed baseline")
    ax[1].scatter(x, col("poly"), s=14, color="#007F77", label="Local cubic")
    ax[1].set_ylabel("Residual (ppm)")
    ax[1].set_xlabel("Hours from predicted transit center")
    ax[1].legend(loc="lower right", frameon=False)
    ax[0].text(-19, 0, "Gap in observations", va="center", fontsize=11, color="#475C6A")
    fig.subplots_adjust(left=0.155, right=0.955, top=0.8, bottom=0.125, hspace=0.12)
    fig.text(
        0.045,
        0.915,
        "A gap can turn a steady rise into an apparent transit",
        size=16,
        weight="bold",
        color="#15344A",
    )
    fig.text(
        0.045,
        0.86,
        "Kepler-1524   /   Quarter 11   /   Shading marks the proposed transit window",
        size=11,
        color="#475C6A",
    )
    fig.savefig("curvegaps.png", dpi=165)


if __name__ == "__main__":
    if "--plot" not in sys.argv:
        control()
        run()
    plot()
