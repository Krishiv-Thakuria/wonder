"""Plot picked four-season comparisons in full seven-season context."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from common import OUT, members
from seasons import EDGES, YEARS, rank, sample


def draw():
    h,a=sample()
    top=rank(a).head(5)
    m=members()
    ink,gray="#132840","#4a6079"
    fig,grid=plt.subplots(5,2,figsize=(12,11),sharex=True)
    fig.subplots_adjust(left=.18,right=.983,top=.845,bottom=.11,wspace=.13,hspace=.24)
    fig.text(.027,.955,"NGC 2264     /     ZWICKY TRANSIENT FACILITY     /     JUL 2018 – JUN 2025",
             fontsize=10,color="#287777",weight="bold")
    fig.text(.025,.907,"Five stars that changed from season to season",fontsize=23,weight="bold",color=ink)
    fig.text(.027,.875,"Each dot is one night. Dark bars mark seasonal medians. Higher means brighter. The vertical scales vary.",
             fontsize=12,color=gray)
    for i,row in enumerate(top.itertuples()):
        for j,(band,col,name) in enumerate([(2,"#b3482a","Red filter   /   r"),(1,"#007972","Green filter   /   g")]):
            ax=grid[i,j]
            d=h[(h.seq==row.seq)&(h.filterid==band)]
            med=a[(a.seq==row.seq)&(a.band==band)]
            boundary=row.start-2018
            ax.axvspan(EDGES[boundary-2],EDGES[boundary],color="#eef0f6",lw=0)
            ax.axvspan(EDGES[boundary],EDGES[boundary+2],color="#faeed5",lw=0)
            ax.scatter(d.t,d.mag,color=col,s=5,lw=0,alpha=.54)
            for item in med.itertuples():
                ax.plot([item.t0,item.t1],[item.med]*2,lw=2.5,color=ink,solid_capstyle="round")
            ax.invert_yaxis()
            ax.set_xlim(EDGES[0],EDGES[-1])
            ax.set_xticks((EDGES[1:]+EDGES[:-1])/2,[str(y) for y in YEARS])
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4,prune="both"))
            ax.spines[["top","right","left"]].set_visible(False)
            ax.spines["bottom"].set_color("#ced7e0")
            ax.tick_params(axis="both",colors=gray,length=0,labelsize=9,pad=4)
            if not i:
                ax.set_title(name,loc="left",fontsize=12,weight="bold",color=col,pad=7)
        y=grid[i,0].get_position().y0+.5*grid[i,0].get_position().height
        f=10**(-.4*row.dm_r)
        fig.text(.027,y+.017,f"Mon-{m.loc[row.seq,'Mon']}",fontsize=15,weight="bold",color=ink)
        fig.text(.027,y-.008,f"{f:.2f}× red flux",fontsize=11,color=ink)
        fig.text(.027,y-.030,f"split in {row.start}",fontsize=10,color=gray)
    fig.text(.027,.061,"Shading compares two earlier seasons (blue) with the next two (gold). Labels give the ratio of geometric mean fluxes.",
             fontsize=10,color=gray)
    fig.text(.027,.039,"Years mark July starts. Axes show magnitudes. Only detections passing quality cuts are shown. Mon-94 has a bright neighbor.",
             fontsize=10,color=gray)
    fig.text(.027,.017,"ZTF DR24 via IRSA  •  Field 513  •  Top five by separation of red seasonal medians among 529 candidates",
             fontsize=9,color=gray)
    fig.savefig(OUT/"seasons.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    draw()
