"""Summarize all held K2 forecasts, the brightening and the four possible alias phases."""

from auditback import stream, read, basic
from beatlist import write
from collections import Counter
from recoverever import fetch, extract, np
import sys


def fold():
    k = "201160662"
    r = next(
        v
        for v in stream("backtest")
        if v["epic"] == k and v["flags"] == "clean" and int(v["wide_pass"])
    )
    p, e = map(float, (r["period"], r["epoch"]))
    obs, _ = fetch(k, 1)
    t, y = extract(obs)
    z = ((t - e) / p + 0.5) % 1 - 0.5
    a = []
    for i in range(100):
        mid = (i + 0.5) / 100 - 0.5
        sel = abs(z - mid) < 0.005
        if not sel.any():
            continue
        vals = np.percentile(y[sel], [16, 50, 84], axis=0)
        a.append(
            dict(
                phase=mid,
                n=int(sum(sel)),
                low=vals[0, 0],
                cor=vals[1, 0],
                high=vals[2, 0],
                pld=vals[1, 1],
            )
        )
    write("backrise.csv", a)


def summarize():
    tests = list(stream("backtest"))
    events = [
        r
        for r in stream("backevents")
        if r["epic"] == "220598367"
        and r["sign"] == "1"
        and r["rank"] == "5"
        and r["version"] == "fit"
        and r["flags"] == "plus"
    ]
    shifts = read("backmax.csv")
    print(
        "trials",
        len(tests),
        "windows",
        sum(int(r["n"]) for r in tests),
        "stars",
        len(set(r["epic"] for r in tests)),
    )
    print(
        "maximum quantiles",
        np.percentile(
            [max(float(r[k]) for k in ("all_dip", "all_rise")) for r in shifts],
            [0, 50, 95, 100],
        ),
    )
    for sign in ["1", "-1"]:
        sel = [r for r in tests if r["sign"] == sign and basic(r)]
        print(
            "basic",
            sign,
            len(sel),
            "forecasts",
            len(set((v["epic"], v["rank"]) for v in sel)),
            "fields",
            len(set(v["epic"] for v in sel)),
            Counter(v["flags"] for v in sel),
        )
    passes = [r for r in tests if int(r["wide_pass"])]
    assert {(r["epic"], r["sign"], r["rank"], r["version"]) for r in passes} == {
        ("201160662", "-1", "7", "initial")
    }
    for row in passes:
        print(row["flags"], row["positive"], row["n"], row["lower"], row["all_exceed"])
    z = next(
        r
        for r in tests
        if r["epic"] == "220598367"
        and r["sign"] == "1"
        and r["rank"] == "5"
        and r["version"] == "fit"
        and r["flags"] == "plus"
    )
    ep = next(
        r
        for r in read("backbinary.csv")
        if r["epic"] == z["epic"] and r["binary"] == "3"
    )
    rows = []
    for r in events:
        t = float(r["btjd"])
        m = round((t - float(z["epoch"])) / float(z["period"]))
        p = float(ep["p"])
        dt = ((t - float(ep["e"]) + 0.5 * p) % p - 0.5 * p) * 24
        rows.append(
            dict(
                btjd=t,
                cycle=m,
                residue=m % 4,
                cor=r["cor"],
                pld=r["pld"],
                binary_hours=dt,
            )
        )
    write("backfour.csv", rows)
    for g in range(4):
        b = [v for v in rows if v["residue"] == g]
        vals = np.array([min(float(v["cor"]), float(v["pld"])) for v in b])
        print(
            "quarter",
            g,
            len(b),
            int(sum(vals > 0)),
            round(float(np.median(vals)), 2),
            np.round(np.percentile([v["binary_hours"] for v in b], [0, 50, 100]), 2),
        )


def plot():
    import matplotlib.pyplot as plt

    a = read("backrise.csv")
    b = read("backfour.csv")
    f, (l, r) = plt.subplots(1, 2, figsize=(11.3, 4.3))

    def vector(k):
        return np.array([float(v[k]) for v in a])

    t = vector("phase")
    l.fill_between(
        t, vector("low") / 1000, vector("high") / 1000, alpha=0.19, color="#006d76"
    )
    l.plot(t, vector("cor") / 1000, color="#006d76")
    l.axvspan(
        -0.5 * 0.09375 / 1.540895, 0.5 * 0.09375 / 1.540895, color="#d98535", alpha=0.31
    )
    l.set(
        xlabel="Phase of the 1.540895-day prediction",
        ylabel="Relative brightness (ppt)",
    )
    l.set_title(
        "EPIC 201160662   /   a repeating rise",
        loc="left",
        pad=14,
        weight="bold",
        fontsize=12,
    )
    for j in [False, True]:
        q = [v for v in b if (v["residue"] == "1") == j]
        r.scatter(
            [float(v["btjd"]) for v in q],
            [float(v["cor"]) for v in q],
            s=28,
            c="#c55c24" if j else "#006d76",
            marker="D" if j else "o",
            label="Every fourth event" if j else "Other three groups",
        )
    r.axhline(0, c="#4c4c4c", lw=0.8)
    r.set(xlabel="Time (BJD − 2457000)", ylabel="Standardized loss, clipped to ±5")
    r.set_ylim(-7,5.7)
    r.legend(frameon=False, loc="lower left", fontsize=9, ncol=2)
    r.set_title(
        "EPIC 220598367   /   a binary eclipse",
        loc="left",
        pad=14,
        weight="bold",
        fontsize=12,
    )
    for ax in (l, r):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.14)
        ax.set_axisbelow(True)
    f.tight_layout(pad=1.5)
    f.savefig("backsummary.png", dpi=158)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fold()
    summarize()
    plot()
