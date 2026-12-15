"""Audit a 1.047-day alias of a previously reported 1.396-day signal using TESS only."""

from backward import read, write, np, base, train, cache
from compact109 import collect
from k2search import mask
from pathlib import Path
import matplotlib.pyplot as plt
import sys

epic = "210666756"


def ref():
    a = [r for r in read(base / "backcrossings.csv") if r["tic"] == "242942524"]
    return max(a, key=lambda r: float(r["snr"]))


def measure():
    row = next(r for r in read(base / "backhosts.csv") if r["epic"] == epic)
    if "--fetch" in sys.argv:
        cache.mkdir(exist_ok=True)
        for f in row["tess"].split():
            collect(f)
    pred, events = train(row, False)
    tce = ref()
    v = pred[0]
    assert int(v["sign"]) == 1 and int(v["rank"]) == 1
    p, e, d = map(float, (tce["period"], tce["epoch"], tce["hours"]))
    entries = []
    for u in events:
        if int(u["rank"]) != 1 or int(u["sign"]) != 1:
            continue
        t = float(u["center"])
        dist = (t - e + p / 2) % p - p / 2
        entries.append(
            dict(
                **u,
                delta_hours=dist * 24,
                overlap=int(abs(dist) < (d / 24 + v["width"]) / 2),
                originally_unmasked=int(mask(np.array([t]), row)[0]),
            )
        )
    write("wrap756.csv", entries)
    write("wrappeak.csv", [v])


def check(rows, v):
    p, e = float(v["period"]), float(v["epoch"])
    anchor = ref()
    tp, te, w = map(float, (anchor["period"], anchor["epoch"], anchor["hours"]))
    t = np.array([float(r["center"]) for r in rows])
    assert (
        np.max(abs(t - e - np.array([int(r["cycle"]) for r in rows]) * p))
        <= 1 / 192 + 1.0e-8
    )
    overlap = abs((t - te + tp / 2) % tp - tp / 2) < (w / 24 + float(v["width"])) / 2
    assert (overlap == [bool(int(r["overlap"])) for r in rows]).all()
    z = np.array([[float(r[f]) for f in ["corrected_z", "raw_z"]] for r in rows])
    print("slip per four", (4 * p - 3 * tp) * 1440, "min")
    for name, use in [
        ("all", np.ones(len(rows), bool)),
        ("overlapping", overlap),
        ("rest", ~overlap),
    ]:
        vals = z[use].sum(axis=0) / np.sqrt(use.sum())
        print(
            name,
            use.sum(),
            np.round(vals, 3),
            round(vals.mean(), 3),
            round(z[use].sum() / z.sum(), 4),
        )
    assert abs(z.mean(axis=1).sum() / np.sqrt(len(z)) - float(v["score"])) < 1.0e-5
    for epoch in [t < 3000, t > 3000]:
        for state in [True, False]:
            print(
                "residues",
                set(
                    int(r["cycle"]) % 4
                    for r, ok in zip(rows, epoch & (overlap == state))
                    if ok
                ),
            )
    return t, overlap, z.mean(axis=1)


def plot(t, overlap, z):
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#d1d9dd",
            "text.color": "#172d3e",
            "xtick.color": "#476172",
            "ytick.color": "#476172",
            "font.size": 11,
        }
    )
    fig, ax = plt.subplots(1, 2, sharey=True, figsize=(10.5, 4.6))
    fig.subplots_adjust(left=0.09, bottom=0.215, top=0.71, right=0.97, wspace=0.08)
    fig.text(
        0.045,
        0.89,
        "How a known signal imitated a shorter orbit",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.045,
        0.80,
        "EPIC 210666756    /    48 measured windows at the proposed 1.04688-day period",
        fontsize=12,
    )
    for a, subset, name in zip(
        ax, [t < 3000, t > 3000], ["Sectors 42–44", "Sectors 70–71"]
    ):
        a.axhline(0, color="#b6c4ce")
        a.set_title(name, fontsize=11, loc="left")
        for match, color, label in [
            (True, "#b74629", "Overlaps the known 1.39645-day signal"),
            (False, "#147c81", "Other windows"),
        ]:
            use = subset & (overlap == match)
            a.vlines(t[use], 0, z[use], color=color, alpha=0.38, lw=1.4)
            a.scatter(t[use], z[use], s=30, c=color, label=label)
        a.set_xlabel("Time (BTJD)")
        a.set_ylim(-2.5, 5)
    ax[0].set_ylabel("Signed depth score")
    fig.legend(
        *ax[0].get_legend_handles_labels(), loc="lower center", ncol=2, frameon=False
    )
    fig.savefig("wrap756.png", dpi=150)


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        measure()
    plot(*check(read("wrap756.csv"), read("wrappeak.csv")[0]))
