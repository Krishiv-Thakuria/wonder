"""Compare fitted seasonal amplitudes, visits and second-survey measurements."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import OUT
from modulation import PERIOD

INK="#152c49"
GREY="#495e75"
BRIGHT="#026e75"
WEAK="#a74729"


def make():
    fits=pd.read_csv(OUT/"rhythms.csv")
    dates=pd.read_csv(OUT/"matched_dates.csv")
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY})
    fig=plt.figure(figsize=(12,9),facecolor="white")
    fig.text(.067,.947,"The same rhythm can grow louder or quieter",fontsize=22,weight="bold")
    fig.text(.067,.905,"The charts track the regular part of each star’s brightness changes over eight observing seasons.",fontsize=12)
    grids=fig.add_gridspec(3,2,left=.095,right=.97,top=.815,bottom=.128,hspace=.50,wspace=.19,
                            height_ratios=[1.22,1,1])
    for j,(n,high,low) in enumerate([(21,2019,2023),(56,2022,2020)]):
        p=PERIOD[n]
        f=fits[fits.Mon==n].set_index("year")
        d=pd.read_csv(OUT/f"visits{n}.csv")
        ax=fig.add_subplot(grids[0,j])
        ax.set_title(f"Mon-{n}   /   {p:.2f} days",loc="left",fontsize=15,pad=11,weight="bold")
        for y,m in f.iterrows():
            color=BRIGHT if y==high else WEAK if y==low else "#8495a8"
            ax.errorbar(y,m.amp,yerr=[[min(m.radius_7,m.amp)],[m.radius_7]],marker="o",
                        capsize=4,lw=2,markersize=8,color=color)
        ax.set_xticks(range(2018,2026),labels=[str(i) for i in range(2018,2026)],fontsize=9)
        ax.set_xlim(2017.5,2025.5)
        ax.set_ylim(-.008,.29 if n==21 else .2)
        if j==0:
            ax.set_ylabel("Semi-amplitude (mJy)")
        for i,y in enumerate([high,low]):
            a=fig.add_subplot(grids[1+i,j])
            v=d[d.year==y].copy()
            m=f.loc[y]
            v["phase"]=(v.t/p-m.phase+.5)%1
            v["model"]=-np.cos(2*np.pi*v.phase)*m.amp
            v["residual"]=v.flux-v.model
            v["centered"]=v.flux-v.groupby("ref").residual.transform("mean")
            q=dates[(dates.Mon==n)&(dates.year==y)]
            ph=(q.t/p-m.phase+.5)%1
            flux=3631000*10**(-.4*q.corrected_mag)
            center=(flux+m.amp*np.cos(2*np.pi*ph)).mean()
            color=BRIGHT if i==0 else WEAK
            a.scatter(v.phase,v.centered,s=18,alpha=.61,color=color,linewidths=0,label="ASAS-SN")
            a.scatter(ph,flux-center,facecolor="none",edgecolor=INK,s=30,marker="D",lw=.9,label="ZTF")
            t=np.linspace(0,1,300)
            a.plot(t,-np.cos(2*np.pi*t)*m.amp,color=color,lw=2)
            a.set_title(f"{y} season    /    {len(v)} visits, {len(q)} ZTF nights",fontsize=11,loc="left",weight="bold",pad=5)
            a.set_ylim(-.41,.41)
            a.set_xlim(-.016,1.016)
            a.set_xticks([0,.25,.5,.75,1.])
            if i==1:
                a.set_xlabel("Fraction of a cycle, peak placed at 0.5")
            if j==0:
                a.set_ylabel("Flux change (mJy)")
    for a in fig.axes:
        a.grid(axis="y",color="#e2e9ef")
        a.set_axisbelow(True)
        a.tick_params(length=0,pad=4)
        a.spines[:].set_visible(False)
    fig.text(.067,.026,"Circles and curves show ASAS-SN g. Open diamonds show ZTF g. Bars are approximate joint 95% bounds from week-long blocks.",
             color=GREY,fontsize=10)
    fig.savefig(OUT/"rhythms.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    make()
