"""Test a TESS-only prediction using individual G measurements of a displaced binary."""

from pathlib import Path
import csv, requests
import numpy as np
import matplotlib.pyplot as plt
from gaia_eb import region

source = "5810313912164257664"
p = 2.1747242805338263
epoch = 4076.58627522013


def gaia():
    path = Path("viz.txt")
    if not path.exists():
        r = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={"-source": "I/355/epphot", "Source": source, "-out.max": 5000},
            timeout=75,
        )
        r.raise_for_status()
        assert source in r.text
        path.write_bytes(r.content)
    rows = [
        r
        for r in csv.DictReader(
            (x for x in path.read_text().splitlines() if x and not x.startswith("#")),
            delimiter="\t",
        )
        if r["Source"] == source and r["Gmag"].strip()
    ]
    return np.array(
        [
            [float(r[k]) for k in ["TimeG", "Gmag", "RA_ICRS", "DE_ICRS", "GrVFlag"]]
            for r in rows
        ]
    )


def delta(t, per):
    return (t - epoch + per / 2) % per - per / 2


if __name__ == "__main__":
    t, y, ra, dec, flag = gaia().T
    t = t - 1802.5
    dx = (ra[0] - 268.055336) * 3600 * np.cos(np.radians(dec[0]))
    dy = (dec[0] + 70.019267) * 3600
    q = delta(t, p)
    print("offset and total", dx, dy, np.hypot(dx, dy))
    print(len(t), "measurements", sum(flag), "rejected")
    print("faintest rows: time, mag, offset in minutes, flag")
    ix = np.argsort(-y)[:5]
    print(np.column_stack([t, y, q * 1440, flag])[ix])
    print("within 90 minutes", np.sum(abs(q) < 90 / 1440))
    print("faintest fractional loss", 1 - 10 ** (-0.4 * (y.max() - np.median(y))))
    # Count how many alternative phases place all five faintest measurements in the window.
    phases = np.arange(20000) / 20000 * p
    print(
        "control phases",
        np.sum(np.all(abs(delta(t[ix, None] + phases, p)) < 90 / 1440, axis=0)),
    )
    catalog = next(r for r in region(268.055336, -70.019267) if r["Source"] == source)
    print("catalog period", 1 / float(catalog["Freq"]))
    plt.rcParams.update(
        {"font.size": 11, "axes.spines.right": False, "axes.spines.top": False}
    )
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(10.5, 4.4), width_ratios=[1.25, 1], sharey=True
    )
    fig.subplots_adjust(left=0.09, right=0.98, top=0.76, bottom=0.22, wspace=0.13)
    fig.text(
        0.09, 0.91, "The eclipses come from a neighboring star", weight="bold", size=17
    )
    fig.text(
        0.09,
        0.83,
        "Gaia DR3 5810313912164257664    /    19.9″ from TIC 294883738    /    TESS prediction every 2.174724 days",
        size=10,
        color="#344758",
    )
    for ax1, lim in [(ax, 27), (bx, 3.5)]:
        ax1.axvspan(-1.5, 1.5, color="#e4f0fc")
        ax1.axvline(0, color="#496982", lw=0.9, ls="--")
        ax1.scatter(q * 24, y, color="#244964", s=20)
        ax1.scatter(q[ix] * 24, y[ix], color="#bf4a20", s=36, zorder=4)
        ax1.scatter(
            q[flag > 0] * 24,
            y[flag > 0],
            s=95,
            facecolors="none",
            edgecolors="#bf4a20",
            zorder=5,
        )
        ax1.set_xlim(-lim, lim)
        ax1.grid(axis="y", alpha=0.2)
    ax.invert_yaxis()
    ax.set_ylabel("Gaia G magnitude")
    ax.set_xlabel("Hours from predicted eclipse")
    bx.set_xlabel("Same observations, enlarged")
    fig.text(
        0.09,
        0.035,
        "Orange marks the five faintest readings. Rings mark two flagged by Gaia. Blue shows the predicted time ±90 minutes.",
        size=9,
    )
    fig.savefig("neighbor.png", dpi=170)
