"""Regenerate annotated TESS data views. No decorative sky rendering."""
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from common import OUT, tess
from blink import bin_time, lc, localize, WINDOWS

INK = "#172e44"
TEAL = "#007776"
ROSE = "#b8432f"
GRAY = "#4b6373"
PAPER = "#fbfaf5"
LINE = "#d9e0de"
mpl.rcParams.update({"font.size": 10.5, "axes.titlecolor": INK, "text.color": INK,
                     "axes.labelcolor": GRAY, "axes.edgecolor": LINE, "axes.spines.top": False,
                     "axes.spines.right": False, "xtick.color": GRAY, "ytick.color": GRAY,
                     "axes.facecolor": PAPER, "figure.facecolor": PAPER, "font.family": "DejaVu Sans"})


def sky(ax, data, x, y, title, diff=False):
    if diff:
        scale = abs(data[round(y), round(x)])
        ax.imshow(data, vmin=-scale, vmax=scale, cmap="RdBu_r", origin="lower", interpolation="nearest")
    else:
        ax.imshow(np.arcsinh(data/20), cmap="magma", origin="lower", interpolation="nearest")
    ax.scatter([x], [y], s=245, facecolors="none", edgecolors="#23ffff" if not diff else INK,
               linewidths=1.6)
    ax.set_xlim(round(x)-3.5, round(x)+3.5)
    ax.set_ylim(round(y)-3.5, round(y)+3.5)
    ax.axis("off")
    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)


def draw(n):
    first = n == 21
    cube = tess(n,111)
    t, a, r, x, y, w, background = cube
    full = lc(cube)
    df = bin_time(full, 96 if first else 48)
    e = [entry for entry in WINDOWS[n] if entry[1] == 111]
    fig = plt.figure(figsize=(11.8,8.7))
    fig.text(.065,.94, f"NGC 2264    /    MON-{n}       •       NASA TESS    /    SECTOR 111       •       DECEMBER 2026",
             color=TEAL, fontweight="bold", fontsize=10)
    fig.text(.064,.879,"Two dips about 19 hours apart" if first else "A smaller dip between two broad fades",
             fontsize=26, fontweight="bold")
    fig.text(.065,.836,("Similar pairs appeared in 2008. These two dips put the pattern back in view 18 years later."
                      if first else "All three losses peak at the same pixel. The two broad fades are about six days apart."), fontsize=12)
    ax = fig.add_axes([.102,.517,.847,.26])
    ax.grid(axis="y", color=LINE, lw=.7, zorder=0)
    norm = np.median(full.core)
    for k, color, label in [("weighted", "#8fbcb3", "Weighted aperture"),("core", INK, "Central pixel")]:
        v = df[k]/np.median(full[k])*100
        ax.scatter(df.t, v, color=color, s=7 if first else 5, lw=0, alpha=.8, label=label, zorder=3)
    ax.axhline(100, lw=.8, color=GRAY, alpha=.6, zorder=1)
    ax.set_ylim((84,108) if first else (79,110))
    ax.set_xlim((4384.,4386.1) if first else (4377.85,4390.45))
    ax.xaxis.set_major_locator(MultipleLocator(.25 if first else 1))
    ax.ticklabel_format(useOffset=False)
    ax.set_xlabel("Time at the Solar System barycenter  (BJD − 2,457,000)", labelpad=8)
    ax.set_ylabel("Light relative to the\nsector median (%)", labelpad=6)
    if not first:
        ax.axvspan(4383.76,4383.98, color="#ced5d8", alpha=.6)
    for tag,_,c,l,h,width in e:
        ax.axvspan(c-width,c+width, color="#ecc6b9", alpha=.32, lw=0,zorder=1)
        ax.text(c, 85 if first else 80.4, tag, fontweight="bold",color=ROSE,ha="center", fontsize=12)
    ax.legend(loc="upper right",frameon=False, ncol=2, fontsize=9,markerscale=2,
              labelspacing=.5, handletextpad=.1)
    fig.text(.074,.406,"Where did the light disappear?",fontsize=14,fontweight="bold")
    fig.text(.074,.375,"The circle marks the catalog position. Red shows light lost compared with nearby times. Blue shows a gain.",
             color=GRAY,fontsize=10.5)
    panels = [(np.median(a,axis=0), "Median TESS image",False)]
    for entry in e:
        row, diff = localize(cube,entry)
        panels.append((diff, f"{entry[0]}    /    {row['core_pct']:.1f}% less light",True))
    for cx, (data,title,is_diff) in zip(np.linspace(.19,.82,len(panels)),panels):
        sky(fig.add_axes([cx-.09,.13,.18,.183]), data,x,y,title,is_diff)
    caveat = ("A fainter star 1.2″ away is unresolved. The images cannot tell which member of the pair changed."
              if first else "The gray band is a data gap. Two broad fades alone cannot show that the period changed.")
    fig.text(.065,.092,caveat,fontsize=10.5,fontweight="bold")
    fig.text(.065,.062,"Percentages use a local baseline in the central pixel. Nearby light dilutes the signal. Each square spans 7 × 7 pixels.",color=GRAY,fontsize=9.3)
    fig.text(.065,.032,"NASA TESS  /  STScI MAST TESScut     •     "+("15" if first else "30")+"-minute medians     •     21″ per pixel     •     Historical reference  Stauffer et al. (2015)",color=GRAY,fontsize=9.3)
    fig.savefig(OUT / f"mon{n}.png",dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    for n in [21,56]:
        draw(n)
