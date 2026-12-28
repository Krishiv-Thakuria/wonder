"""Plot all 36 phase-selected images as matched groups. Same scale within each row."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from common import OUT

INK="#18334d"
GREY="#4d5d70"
TEAL="#006f72"
PEACH="#b34729"
ID="3326929672332619136"


def render(df,pictures,s):
    p=df[(df.source_id==ID)&(df.radius==2.5)]
    arrays={}
    for year,q in p.groupby("year"):
        for group,g in q.groupby("group"):
            arrays[year,group]=np.median([pictures[d] for d in g.date if d in pictures],axis=0)
    vmax=np.max([abs(arrays[y,"high"]-arrays[y,"low"]) for y in p.year.unique()])
    v=np.max([a.max() for a in arrays.values()])
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY})
    fig=plt.figure(figsize=(11.5,9.2),facecolor="white")
    fig.text(.051,.943,"Could another telescope pick the bright nights?",fontsize=22,weight="bold")
    fig.text(.051,.902,"Mon-21   /   ASAS-SN picked the dates using a 3.15-day cycle. ZTF images provided the check.",fontsize=12)
    fig.text(.052,.835,"Season",weight="bold",fontsize=12)
    for x,label in [(.241,"Predicted low"),(.404,"Predicted high"),(.567,"High − low"),(.82,"All 12 nights")]:
        fig.text(x,.835,label,weight="bold",ha="center",fontsize=12)
    for j,y in enumerate([2019,2023,2025]):
        b=.61-.236*j
        low,high=arrays[y,"low"],arrays[y,"high"]
        fig.text(.052,b+.115,str(y),fontsize=15,weight="bold")
        stats=s[(s.year==y)&(s.radius==2.5)].iloc[0]
        fig.text(.052,b+.079,f"{stats['diff']:+.2f} mJy",weight="bold",fontsize=11,color=TEAL)
        fig.text(.052,b+.051,f"{int(stats.winning)}/{int(stats.pairs)} pairs",color=GREY,fontsize=10)
        for i,a in enumerate([low,high,high-low]):
            ax=fig.add_axes([.164+.163*i,b,.154,.193])
            if i<2:
                ax.imshow(np.arcsinh(a*13/v),cmap="magma",origin="lower",vmin=-.15,vmax=3.3)
            else:
                ax.imshow(a,cmap="RdBu_r",origin="lower",vmin=-vmax,vmax=vmax)
            ax.add_patch(Circle((14,14),5.5,fill=False,edgecolor="white" if i<2 else INK,lw=.85))
            ax.axis("off")
        ax=fig.add_axes([.717,b,.204,.193])
        ax.axhline(0,lw=1,color="#cad5de",zorder=0)
        a=p[p.year==y]
        overall=a.flux.median()
        for i,group in enumerate(["low","high"]):
            u=a[a.group==group].sort_values("date")
            c=PEACH if i==0 else TEAL
            offsets=np.linspace(-.23,.23,len(u))
            ax.scatter(i+offsets,u.flux-overall,s=31,facecolors=c,edgecolors="white",lw=.6)
            ax.plot([i-.31,i+.31],[u.flux.median()-overall]*2,color=c,lw=2)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e5eaf0")
        ax.tick_params(length=0,pad=4)
        ax.set_xlim(-.55,1.55)
        lim=max(.41,1.09*p.groupby("year").flux.transform(lambda x:abs(x-x.median())).max())
        ax.set_ylim(-lim,lim)
        ax.set_xticks([0,1],labels=["Low","High"])
        if j==1:
            ax.set_ylabel("Flux vs median (mJy)",labelpad=6)
    fig.text(.052,.068,"Low and high panels each combine six images. Red marks extra light on predicted high nights. Differences use one scale.",fontsize=10)
    fig.text(.052,.036,"Pairs count how often a predicted high night outshone a low night. ZTF g, 29 arcsec per square, north up and east left.",fontsize=10,color=GREY)
    fig.savefig(OUT/"phase_groups.png",dpi=165)
    plt.close(fig)
