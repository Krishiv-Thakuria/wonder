"""Show the five shoulder and trough averages and the entire search comparison."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import OUT
from doublet import series,SECTORS

INK="#142d48"
GREY="#425b72"
RED="#bb4325"
TEAL="#056b76"


def make():
    d=pd.read_csv(OUT/"double_search.csv")
    row=d[(d.sector==111)&(d.aperture=="core")&(d.search=="historical")&(d.width_h==4)].iloc[0]
    t,h=series(111)
    x=24*(t-row.center_btjd)
    y=h.core.to_numpy()
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY})
    fig=plt.figure(figsize=(11.5,7.8),facecolor="white")
    fig.text(.068,.939,"How unusual was the double dip at Mon-21?",weight="bold",fontsize=21)
    fig.text(.068,.886,"The December 2026 pair stands out in the telescope data. A similar pattern can also arise by chance.",fontsize=12)
    ax=fig.add_axes([.107,.55,.842,.265])
    ax.plot(x,y,color="#859cb1",lw=1.2,marker=".",ms=4)
    centers=np.arange(-2,3)*row.sep_h/2
    averages=[np.nanmean(y[abs(x-c)<2]) for c in centers]
    ax.plot(centers,averages,ls="--",lw=1,color=TEAL)
    for i,(c,m) in enumerate(zip(centers,averages)):
        ax.plot([c-2,c+2],[m,m],lw=4,color=TEAL,solid_capstyle="round")
    ax.set_ylim(-14,9)
    ax.set_xlim(-25,25)
    ax.set_xticks(np.arange(-24,25,6))
    ax.set_xlabel("Hours from 10 December 2026, 08:30 TDB")
    ax.set_ylabel("Light vs median (%)")
    ax.annotate("Recovery",xy=(0,averages[2]+.6),xytext=(0,4.8),ha="center",weight="bold",
                arrowprops=dict(arrowstyle="->",color=INK))
    ax.text(-24,6.5,"TESS   /   30-minute bins",fontsize=10,color=GREY)
    ax.text(24,6.5,"Teal bars   /   4-hour means",fontsize=10,color=TEAL,ha="right")
    hst=pd.read_csv(OUT/"double_histogram.csv")
    s=pd.read_csv(OUT/"double_surrogates.csv")
    sim=s.iloc[-1]
    b=fig.add_axes([.107,.166,.375,.212])
    c=fig.add_axes([.602,.166,.347,.212])
    b.set_title("Strongest pair by TESS window",weight="bold",fontsize=12,loc="left",pad=12)
    b.bar(np.arange(4),s.observed.iloc[:-1],color=["#7a98af"]*3+[TEAL],width=.64)
    b.set_xticks(range(4),labels=["2018–19","2020–21","2024–25","2026"],fontsize=10)
    b.set_ylabel("Weakest step (%)")
    b.axhline(0,color=INK,lw=1)
    b.set_ylim(-2.15,3.5)
    c.bar(hst.left_pct,hst["count"],align="edge",width=.24,color="#7697ac")
    c.axvline(sim.observed,color=RED,lw=2)
    c.set_xlim(-.1,7.6)
    c.set_title("Best pair in each simulated search",weight="bold",fontsize=12,loc="left",pad=12)
    c.set_ylabel("Searches")
    c.text(sim.observed+.38,c.get_ylim()[1]*.89,"Observed",color=RED,weight="bold",fontsize=10)
    c.set_xlabel("Weakest step (%)")
    for a in fig.axes:
        a.set_axisbelow(True)
        a.grid(axis="y",lw=.8,color="#dbe4ec")
        a.spines[:].set_visible(False)
        a.tick_params(length=0,pad=5)
    fig.text(.068,.039,f"Of {sim.draws:,} searches with randomized phases, {sim.at_least:,} matched or exceeded the observed four-step score.",fontsize=11)
    fig.savefig(OUT/"doublet.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    make()
