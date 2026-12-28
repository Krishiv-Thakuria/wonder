"""Juxtapose flagged and clean sectors of the Mon-6975 record."""
from astropy.time import Time
import matplotlib.pyplot as plt
import matplotlib.dates as md
import numpy as np
from blink import bin_time,lc
from common import OUT
from train import DIPS

INK="#142d48"
TEAL="#076e75"
WARN="#bd5022"
GREY="#476079"


def plot(flagged,clean,diffs):
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY})
    fig=plt.figure(figsize=(11,7.9),facecolor="white")
    fig.text(.064,.934,"Five clear dips and two earlier candidates",weight="bold",fontsize=22)
    fig.text(.064,.879,"Mon-6975   /   TESS marked the first week for possible stray light. The orange points need extra caution.",fontsize=11.8)
    dt=lambda t: Time(np.asarray(t)+2457000,format="jd",scale="tdb").datetime
    ax=fig.add_axes([.105,.572,.839,.229])
    sky=fig.add_axes([.105,.405,.839,.122])
    for data,c in [(flagged,WARN),(clean,TEAL)]:
        q=bin_time(lc(data),24)
        sky.scatter(dt(q.t),q.sky,s=5,color=c)
        a=lc(data)
        p=bin_time(a[a.sky<250],24)
        ax.scatter(dt(p.t),p.core,s=8,color=c)
    for k,t in enumerate([4373.03,4375.83,*DIPS[6975]]):
        ax.axvline(dt(t),c=WARN if k<2 else TEAL,ls=":",lw=.9,alpha=.8)
    for axis in [ax,sky]:
        axis.set_xlim(dt(4370.66),dt(4390.62))
        axis.xaxis.set_major_locator(md.DayLocator(bymonthday=[1,4,7,10,13,16,25,28]))
        axis.xaxis.set_major_formatter(md.DateFormatter("%b %d"))
        axis.grid(axis="y",color="#e2eaf1")
        axis.spines[:].set_visible(False)
        axis.tick_params(length=0,pad=6)
    ax.tick_params(labelbottom=False)
    ax.set_ylabel("Core (e⁻/s)")
    sky.set_ylabel("Sky (e⁻/s)")
    sky.set_yscale("log")
    sky.set_ylim(145,4700)
    sky.minorticks_off()
    sky.set_yticks([200,1000,4000],labels=["200","1,000","4,000"])
    sky.axhline(250,color=INK,ls="--",lw=1)
    sky.text(.48,.62,"The upper plot excludes exposures above the dashed line.",transform=sky.transAxes,fontsize=10)
    vmax=max(float(np.nanmax(dx)) for dx in diffs)
    for j,a in enumerate(diffs):
        p=fig.add_axes([.067+j*.198,.066,.171,.23])
        p.imshow(a,cmap="RdBu_r",origin="lower",vmin=-vmax,vmax=vmax)
        p.scatter(6.2146,6.9902,s=620,edgecolor=INK,facecolor="none",lw=1)
        p.axis("off")
        p.set_title(["28 November","1 December"][j],fontsize=11,weight="bold")
    fig.text(.492,.259,"Where did light go missing?",weight="bold",fontsize=14)
    fig.text(.492,.08,"Red marks a loss in these TESS difference images.\nThe peak falls on the pixel nearest the circled pair\nin both cases. The stars are too close together to\nidentify which one dimmed.\n\nSector 111  /  2026  /  native detector orientation",fontsize=11,linespacing=1.44)
    fig.savefig(OUT/"early.png",dpi=165)
    plt.close(fig)
