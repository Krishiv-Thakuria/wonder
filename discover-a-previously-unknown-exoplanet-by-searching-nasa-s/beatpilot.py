"""A positive control on Kepler-24 c. No held-out quarter enters this plot."""

import sys
import matplotlib.pyplot as plt
from beatfetch import archive, path, stamps, leg, folder, get, unpack, requests
from beatsweep import scan_one, np, read, write, profiles, extract, durations
from beatprofile import known

host = "3231341"


def fetch():
    folder.mkdir(exist_ok=True)
    with requests.Session() as session:
        for q, s in enumerate(stamps):
            if not q or leg(q) != "train" or path(host, q).exists():
                continue
            blob = get(session, archive(host) + "kplr003231341-" + s + "_llc.fits")
            t, y = unpack(blob, host, q)
            import hashlib

            np.savez_compressed(
                path(host, q), t=t, y=y, sha=hashlib.sha256(blob).hexdigest()
            )


def samples(r):
    prof, c, ph = profiles(host, "train")
    _, _, masks = known(host)
    t, q, z = extract(prof, durations.index(r["width"]), r, c, ph)
    pts = []
    for qu in np.unique(q):
        with np.load(path(host, qu)) as f:
            tt, y = f["t"], f["y"][0].astype(float)
        good = np.ones(len(tt), bool)
        for p, e, h in masks:
            good &= abs((tt - e + p / 2) % p - p / 2) > h
        for tc in t[q == qu]:
            ok = good & (abs(tt - tc) < 0.4)
            x = (tt[ok] - tc) * 24
            y0 = y[ok]
            wings = abs(x) > 3.5
            if min(sum(x > 3.5), sum(x < -3.5)) < 3:
                continue
            trend = np.polyval(np.polyfit(x[wings], y0[wings], 1), x)
            for h, y1 in zip(x, (y0 / trend - 1) * 1.0e6):
                pts.append(dict(q=qu, bkjd=tc, hours=h, ppm=y1))
    print(
        len(pts),
        "light measurements across",
        len({r["bkjd"] for r in pts}),
        "complete local baselines",
    )
    return pts


def figure(events, top, hidden):
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.family": "DejaVu Sans",
            "text.color": "#172d3e",
            "axes.labelcolor": "#19364a",
            "axes.edgecolor": "#b1c4cb",
            "xtick.color": "#486273",
            "ytick.color": "#486273",
        }
    )
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11, 4.7), gridspec_kw={"width_ratios": [1, 1.26]}
    )
    fig.subplots_adjust(left=0.08, right=0.974, top=0.705, bottom=0.215, wspace=0.35)
    fig.text(
        0.04,
        0.89,
        "Recovering a known planet from its neighbor’s timing",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.04,
        0.808,
        "Kepler-24 c   /   Positive control   /   Search data only",
        fontsize=12,
        color="#456777",
    )
    order = sorted(top, key=lambda v: v["score"])
    a.barh(
        np.arange(len(order)),
        [v["score"] for v in order],
        color=["#b0c9cd"] * (len(order) - 1) + ["#007c76"],
        height=0.67,
    )
    a.set_yticks(range(len(order)), [f"{v['period']:.3f}" for v in order], fontsize=8.8)
    a.set_ylabel("Best period per band (days)")
    a.set_xlabel("Dip score")
    a.set_xticks([0, 5, 10, 15])
    a.set_title(
        "Twelve predicted bands", loc="left", fontsize=12, weight="bold", pad=12
    )
    x = np.array([float(v["hours"]) for v in events])
    y = np.array([float(v["ppm"]) for v in events])
    b.axhline(0, c="#8597a5", lw=0.7)
    b.scatter(x, y, s=4, color="#769aaa", alpha=0.24, edgecolors="none")
    mid = np.arange(-7.5, 8, 0.75)
    vals = [y[abs(x - u) < 0.375] for u in mid]
    b.errorbar(
        mid,
        [v.mean() for v in vals],
        yerr=[v.std() / np.sqrt(len(v)) for v in vals],
        fmt="o-",
        lw=1.6,
        ms=4,
        color="#007c76",
        ecolor="#006c68",
    )
    b.set(
        xlim=(-7.8, 7.8),
        ylim=(-1220, 850),
        xlabel="Hours from predicted center",
        ylabel="Relative brightness (ppm)",
    )
    b.set_title(
        "Starlight at the winning period",
        loc="left",
        fontsize=12,
        weight="bold",
        pad=12,
    )
    s = max(top, key=lambda v: v["score"])
    fig.text(
        0.04,
        0.043,
        f"Recovered {s['period']:.6f} days    /    Catalog {hidden:.6f} days    /    Dots show individual exposures and 45-minute means.",
        fontsize=10,
        color="#456777",
    )
    fig.savefig("beatpilot.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    r = next(v for v in read("beatstars.csv") if v["kic"] == host)
    if "--plot" in sys.argv:
        top = [
            {**v, "period": float(v["period"]), "score": float(v["score"])}
            for v in read("beatpilot.csv")
            if int(v["sign"]) == 1
        ]
        pts = read("beatflux.csv")
    else:
        if "--fetch" in sys.argv:
            fetch()
        rows = scan_one(host)
        top = [v for v in rows if v["sign"] == 1]
        print(top[0])
        pts = samples(top[0])
        write("beatpilot.csv", rows)
        write("beatflux.csv", pts)
    figure(pts, top, float(r["hidden_p"]))
