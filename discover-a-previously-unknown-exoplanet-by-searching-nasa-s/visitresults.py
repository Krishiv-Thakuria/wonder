"""Review the two test families and check every TESS forecast made by the blind visit scan."""

from beatlist import read
from collections import defaultdict
import numpy as np
import matplotlib.pyplot as plt


def check():
    a = read("visittest.csv")
    clocks = read("visitpred.csv")
    assert len(a) == len(clocks) == 50
    allowed = {(v["tic"], v["name"]) for v in read("trojanfiles_tess.csv")}
    maxima = [float(v["maximum"]) for v in read("visitmax.csv")]
    assert len(maxima) == 8192
    by = defaultdict(list)

    def key(v):
        return v["tic"], v["rank"], v["sign"]

    for v in read("visitwindows.csv"):
        assert (v["tic"], v["file_key"]) in allowed
        by[key(v)].append(v)
    assert set(by) <= {key(v) for v in clocks}
    for r, c in zip(a, clocks):
        assert all(r[k] == v for k, v in c.items())
        v = by[key(r)]
        n = len(v)
        assert n == len(set(u["cycle"] for u in v)) == int(r["ts_n"])
        files = len(set(u["file_key"] for u in v))
        assert files == int(r["ts_files"])
        for u in v:
            mid = float(r["epoch"]) + int(u["cycle"]) * float(r["period"])
            assert abs(mid - float(u["mid"])) < 0.5 / 720 + 1e-9
        z = int(r["sign"]) * np.array(
            [[float(u["z1"]), float(u["z2"])] for u in v]
        ).reshape(n, 2)
        assert (abs(z) <= 5).all()
        pos = int(sum(z.min(1) > 0))
        m = z.sum(0) / np.sqrt(max(n, 1))
        omit = min(np.sort(z, axis=0)[:-1].sum(0)) / np.sqrt(n - 1) if n >= 2 else 0
        np.testing.assert_allclose(
            [pos, *m, min(m), omit],
            [float(r["ts_" + k]) for k in ("positive", "a", "b", "weak", "omit")],
            atol=1e-9,
        )
        basic = pos >= 3 and files >= 2 and min(m) >= 3.5 and omit >= 2
        ge = sum(x >= min(m) for x in maxima)
        assert (ge, basic, basic and ge <= 408) == tuple(
            int(r[k]) for k in ("higher", "basic", "passed")
        )
    print(
        "tested",
        len(a),
        "windows",
        sum(map(len, by.values())),
        "coverage",
        sum(int(v["ts_n"]) >= 3 and int(v["ts_files"]) >= 2 for v in a),
        "pass",
        sum(int(v["passed"]) for v in a),
    )
    for sg in ["1", "-1"]:
        z = [r for r in a if r["sign"] == sg]
        x = max(z, key=lambda r: float(r["ts_weak"]))
        print(sg, x["tic"], x["period"], x["ts_weak"], x["higher"])
    return a


def plot():
    a = check()
    t = read("trojantest.csv")
    f, (ax, b) = plt.subplots(1, 2, figsize=(11.3, 4.7))
    for sign, color, m, text in [
        ("1", "#007078", "o", "Dimming"),
        ("-1", "#c95425", "^", "Brightening"),
    ]:
        g = [
            r
            for r in t
            if r["sign"] == sign
            and int(r["ch_n"]) >= 3
            and int(r["ts_n"]) >= 3
            and int(r["ts_files"]) >= 2
        ]
        ax.scatter(
            [float(v["ch_weak"]) for v in g],
            [float(v["ts_weak"]) for v in g],
            marker=m,
            c=color,
            label=text,
            s=31,
            alpha=0.86,
        )
        v = [
            r
            for r in a
            if r["sign"] == sign and int(r["ts_n"]) >= 3 and int(r["ts_files"]) >= 2
        ]
        b.scatter(
            [float(r["score"]) for r in v],
            [float(r["ts_weak"]) for r in v],
            marker=m,
            c=color,
            label=text,
            s=31,
            alpha=0.86,
        )
    ax.set(xlabel="CHEOPS score", ylabel="TESS score")
    ax.set_title(
        "Shared orbit   /   fixed offset",
        loc="left",
        pad=11,
        weight="bold",
        fontsize=12,
    )
    ax.axvline(2, lw=0.8, ls="--", color="#3c4b54")
    ax.axhline(2, lw=0.8, ls="--", color="#3c4b54")
    ax.annotate(
        "TOI-431 b",
        (-1.23, 7.82),
        xytext=(15, -9),
        textcoords="offset points",
        fontsize=9,
    )
    b.set(
        xlabel="CHEOPS score where the timing was selected",
        ylabel="TESS score at the same timing",
    )
    b.set_title(
        "Free period   /   selected in CHEOPS",
        loc="left",
        pad=11,
        weight="bold",
        fontsize=12,
    )
    b.axhline(3.5, color="#3c4b54", lw=0.8, ls="--")
    for p in (ax, b):
        p.grid(alpha=0.14)
        p.set_axisbelow(True)
        p.spines[["top", "right"]].set_visible(False)
        p.legend(loc="lower left", frameon=False, fontsize=9, ncol=2)
        lo, hi = p.get_ylim()
        p.set_ylim(lo - (hi - lo) * 0.13, hi + 0.25)
    f.tight_layout(pad=1.5)
    f.savefig("visitresults.png", dpi=158)


if __name__ == "__main__":
    plot()
