"""Check the ratio of the three strong frequencies and plot the folded waveform."""

import matplotlib.pyplot as plt
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar
from scipy.stats import binned_statistic

from emberbridge import base, np, read, retrieve, write

rows = read(base / "rapid_input.csv")
t, y, _, sha = retrieve(rows[0]["file"])
assert rows[0]["sha"] == sha
t -= float(rows[1]["epoch"])
x = y[:, 1] - np.median(y[:, 1])
fold = 14001.2
freqs = [19, 21, 23, 42, 44, 46, 65]
lines = []
for subset, ok in [("full", np.isfinite(t)), ("earlier", t < 0), ("later", t >= 0)]:
    q = t[ok]
    z = x[ok] - np.mean(x[ok])
    ls = LombScargle(q, z)
    for k in freqs:
        f0 = k * 86400 / fold
        f = minimize_scalar(
            lambda a, ls=ls: -ls.power(a, method="cython"),
            bounds=(f0 - 0.025, f0 + 0.025),
            method="bounded",
        ).x
        b = 2 * np.mean(z * np.exp(2j * np.pi * f * q))
        lines.append(
            {
                "subset": subset,
                "k": k,
                "seconds": 86400 / f,
                "implied": k * 86400 / f,
                "amplitude": abs(b),
                "phase": np.angle(b) / (2 * np.pi),
            }
        )
write("embercomb.csv", lines)
u = t * 86400 / fold
phase = (u + 0.5) % 1 - 0.5


# Flux in electrons per second in a fixed frequency basis.
def matrix(u):
    a = 2 * np.pi * u[:, None] * np.array(freqs)
    return np.column_stack([np.ones(len(u)), np.cos(a), np.sin(a)])


beta = np.linalg.lstsq(matrix(u), x, rcond=None)[0]
ks = np.arange(1, 71)
power = np.array(
    [2 * abs(np.mean((x - x.mean()) * np.exp(2j * np.pi * k * u))) for k in ks]
)
fig, (ax, bx) = plt.subplots(
    2, 1, figsize=(10.2, 6.6), layout="constrained", height_ratios=[1, 1.3]
)
ink = "#202e43"
color = "#126f87"
accent = "#c44c26"
for a in [ax, bx]:
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(colors=ink)
    a.grid(axis="y", color="#e6e8ee", lw=0.6)
    a.set_axisbelow(True)
ax.bar(ks, power, width=0.72, color=[accent if i in freqs else color for i in ks])
for k in freqs:
    ax.text(k, power[k - 1] + 0.35, str(k), ha="center", fontsize=9, color=ink)
ax.set_xlim(0, 71)
ax.set_ylim(0, 18)
ax.set_title(
    "TIC 149863849    /    Three rapid oscillations dominate the light curve",
    loc="left",
    weight="bold",
    color=ink,
)
ax.set_ylabel("Amplitude (e⁻/s)")
ax.set_xlabel("Cycles per 14,001.2 seconds")
n = 350
centers = (np.arange(n) + 0.5) / n - 0.5


def bins(v):
    return binned_statistic(phase, v, "mean", bins=n, range=[-0.5, 0.5])[0]


grid = np.linspace(-0.5, 0.5, 2001)
bx.scatter(
    centers * fold / 60, bins(x), color=color, s=11, label="TESS sector 104, 40 s bins"
)
bx.plot(
    grid * fold / 60,
    matrix(grid) @ beta,
    color=accent,
    lw=1.4,
    label="Seven fitted harmonics",
)
bx.set_title(
    "Brightness over a single fold of 3.89 hours", loc="left", weight="bold", color=ink
)
bx.set_ylabel("Flux relative to median (e⁻/s)")
bx.set_xlabel("Minutes from the second-ranked dip prediction")
bx.set_xlim(-fold / 120, fold / 120)
bx.set_ylim(-44, 53)
bx.legend(frameon=False, loc="upper right", ncol=2, fontsize=9)
fig.savefig("embercomb.png", dpi=165)
print("RMS of binned values", np.std(bins(x)), np.std(bins(x - matrix(u) @ beta)))
