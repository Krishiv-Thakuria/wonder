"""Common-scale ZTF g cutouts and separate photometry from the ASAS-SN network."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.patches import Circle
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from common import members, OUT
from camera import ztf_late
from remeasure import measure,stamp
from exposures import IMAGE_DIR,url

DATES=["2025-12-22","2026-01-19","2026-09-23","2026-10-19"]
INK="#152c49"
GREY="#435973"
RED="#c4412b"
BLUE="#207994"


def pictures():
    z=pd.read_csv(OUT/"forecast.csv")
    targets=members().loc[[5106,4877]]
    lc=ztf_late()
    for row in z[z.night.isin(DATES)&(z.fid==1)].itertuples():
        img,h=fits.getdata(IMAGE_DIR/url(row).split("/")[-1],header=True)
        w=WCS(h)
        phot=measure(img,w,targets,2.5)
        for seq,v in phot.iterrows():
            pt=targets.loc[seq]
            p=lc[(lc.night==row.night)&(lc.seq==seq)].iloc[0]
            assert abs(v.raw+p.zp-p.mag)<.0001
            a=stamp(img,w,pt.ra,pt.dec,v.bg,p.zp,h["SEEING"])
            yield seq,row.night,p.mag,a


def make():
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY})
    fig=plt.figure(figsize=(11,9),facecolor="white")
    fig.text(.054,.946,"A deep fade and a later rebound at GQ Mon",fontsize=22,weight="bold")
    fig.text(.054,.906,"Both stars appear on the same four ZTF frames. The lower star stays faint throughout.",fontsize=12)
    grid=fig.add_gridspec(2,4,left=.187,right=.947,top=.84,bottom=.405,wspace=.06,hspace=.08)
    for seq,date,mag,a in pictures():
        i=0 if seq==5106 else 1
        j=DATES.index(date)
        ax=fig.add_subplot(grid[i,j])
        ax.axis("off")
        ax.imshow(np.arcsinh(a/20),origin="lower",cmap="magma",vmin=-.18,vmax=4.15)
        ax.add_patch(Circle((14,14),5.5,edgecolor="white",lw=.8,fill=False))
        ax.text(.94,.066,f"g = {mag:.2f}",color="white",ha="right",transform=ax.transAxes,weight="bold")
        if not i:
            ax.set_title(pd.Timestamp(date).strftime("%d %b %Y"),fontsize=12,pad=9)
        if not j:
            ax.text(-.09,.52,["GQ Mon","Mon-349"][i],transform=ax.transAxes,
                    ha="right",weight="bold",fontsize=14)
            ax.text(-.09,.405,["Mon-491","comparison"][i],transform=ax.transAxes,
                    ha="right",color=GREY,fontsize=10)
    fig.text(.187,.378,"North up, east left   /   29 arcsec across   /   One brightness scale for all eight views",color=GREY,fontsize=10)
    v=pd.read_csv(OUT/"ground_recent.csv")
    v=v[v.seq==5106]
    ext=ztf_late()
    ext=ext[ext.seq==5106]
    fig.text(.055,.324,"What a second telescope network saw at GQ Mon",fontsize=15,weight="bold")
    for j,(a,b) in enumerate([("2025-11-01","2026-03-01"),("2026-09-01","2026-12-25")]):
        ax=fig.add_axes([.102+j*.443,.108,.404,.187])
        ax.grid(axis="y",color="#e1e7ed",lw=.8)
        ax.set_axisbelow(True)
        ax.errorbar(pd.to_datetime(v.date),v.flux,yerr=v.err,linestyle="none",marker="o",
                    color=BLUE,markersize=4,lw=1,alpha=.88,label="ASAS-SN")
        ax.scatter(Time(ext.obsjd.to_numpy(),format="jd").datetime,3631000*10**(-.4*ext.mag),
                   marker="D",s=45,color=RED,edgecolors="white",lw=.8,zorder=5,label="ZTF")
        ax.set_xlim(pd.Timestamp(a),pd.Timestamp(b))
        ax.set_ylim(-.28,3.4)
        ax.xaxis.set_major_locator(mdates.MonthLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
        ax.spines[["right","top","left"]].set_visible(False)
        ax.spines["bottom"].set_color(GREY)
        ax.tick_params(length=0,pad=6)
        if j==0:
            ax.set_ylabel("g flux (mJy)")
        else:
            ax.legend(loc="upper right",frameon=False,ncol=2)
    fig.text(.055,.028,"ASAS-SN includes preliminary visits. Different apertures and filters can shift the two flux scales.",fontsize=10,color=GREY)
    fig.savefig(OUT/"two_swings.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    make()
