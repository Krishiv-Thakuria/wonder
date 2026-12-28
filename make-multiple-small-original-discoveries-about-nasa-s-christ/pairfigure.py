"""Make the resolved/unresolved comparison and a four-sector control figure."""
import numpy as np
import pandas as pd
from astropy.time import Time
from common import OUT,tess
from train import position,DIPS
from blink import lc,bin_time
from figures import plt,TEAL,INK,GRAY,ROSE,LINE


def draw_pair():
    samples = pd.read_csv(OUT/"paired_transits.csv").query("keep").copy()
    fig = plt.figure(figsize=(11.6,8.6))
    fig.text(.065,.94,"NGC 2264    /    MON-6975      •      TWO TELESCOPES, TWO SCALES",color=TEAL,
             fontweight="bold",fontsize=11)
    fig.text(.064,.875,"Which star is blinking?",fontsize=28,fontweight="bold")
    fig.text(.065,.832,"Two stars overlap in the TESS image. Gaia sees them separately, just 2.28 arcseconds apart.",fontsize=12)
    ax=fig.add_axes([.1,.55,.845,.212])
    ax.grid(axis="y",color=LINE,lw=.8)
    x=Time(samples.bjd_tdb.values,format="jd",scale="tdb").decimalyear
    for col,c,label,m in [("delta_sw",TEAL,"Southwest","o"),("delta_ne",ROSE,"Northeast","s")]:
        values=samples[col].values
        f=100*10**(-.4*values)
        ax.scatter(x,f,s=35 if m=="o" else 22,color=c,label=label,zorder=3,marker=m,ec="white",lw=.5)
    ax.set_ylim(40,141)
    ax.set_xlim(2014.3,2020.4)
    ax.set_ylabel("Relative light (%)")
    ax.legend(ncol=2,frameon=False,loc="lower right",fontsize=10)
    ax.ticklabel_format(useOffset=False)
    ax.text(2016.6,57,"27 April 2016",color=TEAL,fontweight="bold")
    ax.annotate("",(2016.34,50),(2016.62,56),arrowprops=dict(arrowstyle="-",color=TEAL))
    ax.text(.0,1.065,"Gaia   /   32 matched observations, normalized separately",transform=ax.transAxes,fontweight="bold",size=11)
    fig.text(.065,.462,"The southwestern star had about 11 times the scatter in magnitude across 22 visits.",fontsize=12,fontweight="bold")
    fig.text(.065,.426,"It changed more in all 11 non-overlapping pairs of visits. Its motion also matches the cluster.",fontsize=11)
    ax=fig.add_axes([.1,.162,.845,.196])
    df=bin_time(lc(tess(6975,111,position(6975))),36)
    ax.scatter(df.t,100*df.core/df.core.median(),s=7,color=INK,lw=0)
    for k,d in enumerate(DIPS[6975]):
        ax.axvspan(d-.095,d+.095,color=TEAL,alpha=.15,lw=0)
        ax.text(d,65,str(k+1),ha="center",color=TEAL,fontweight="bold")
    ax.set_ylim(62,115)
    ax.set_xlim(4377.82,4390.45)
    ax.set_ylabel("Relative light (%)")
    ax.ticklabel_format(useOffset=False)
    ax.set_xlabel("December 2026   /   BJD − 2,457,000")
    ax.grid(axis="y",color=LINE)
    ax.text(0,1.065,"TESS   /   Five dips in the combined light, roughly 2.8 days apart",transform=ax.transAxes,fontweight="bold",size=11)
    fig.text(.065,.065,"Gaia identifies the stronger variable in earlier years. It cannot assign the five later dips to an individual star.",fontsize=10.6,fontweight="bold")
    fig.text(.065,.03,"ESA Gaia DR4 G band   •   NASA TESS sector 111, 40-minute central-pixel medians   •   Historical reference  Stauffer et al. (2015)",fontsize=9,color=GRAY)
    fig.savefig(OUT/"mon6975.png",dpi=160)
    plt.close(fig)


def draw_repeat():
    fig=plt.figure(figsize=(11.6,9.4))
    fig.text(.065,.948,"NGC 2264    /    MON-1165      •      NASA TESS     /     FOUR OBSERVING WINDOWS",color=TEAL,
             fontweight="bold",fontsize=10.5)
    fig.text(.064,.89,"A 5½-day rhythm across eight years",fontsize=25,fontweight="bold")
    fig.text(.065,.848,"The shape changes. A similar timescale comes through in each of the four windows.",fontsize=12)
    peaks=pd.read_csv(OUT/"other_sectors.csv").query("Mon==1165").set_index("sector")
    for i,(sector,year) in enumerate([(6,"2018–19"),(33,"2020–21"),(87,"2024–25"),(111,"2026")]):
        frame=lc(tess(1165,sector,position(1165)))
        df=bin_time(frame,24)
        ax=fig.add_axes([.195,.669-.171*i,.745,.136])
        t=(df.t-frame.t.min()).values
        y=100*(df.core/df.core.median()).values
        rad=2*np.pi*t/5.5
        X=np.column_stack([np.ones_like(t),t,np.cos(rad),np.sin(rad)])
        model=X@np.linalg.lstsq(X,y,rcond=None)[0]
        ax.plot(t,model,c=ROSE,lw=2,alpha=.9)
        ax.scatter(t,y,s=6,c=INK,alpha=.72,zorder=2,lw=0)
        ax.set_xlim(-.25,26.5)
        ax.set_ylim(77,123)
        ax.set_yticks([80,100,120])
        ax.grid(color=LINE,lw=.8)
        ax.text(-.183,.70,year,transform=ax.transAxes,fontweight="bold",fontsize=12)
        ax.text(-.183,.44,f"S{sector}",transform=ax.transAxes,color=GRAY)
        ax.text(-.183,.18,f"{peaks.loc[sector,'peak_days']:.2f} d",transform=ax.transAxes,color=TEAL,fontweight="bold")
        if i<3:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Days since first retained exposure in each window")
    fig.text(.065,.072,"Dots show hourly light relative to the median (%). The line fits 5.5 days plus a trend. Each left label gives the strongest period.",fontsize=10)
    fig.text(.065,.039,"A similarly bright star is about one pixel away. Attribution is tentative.    •    STScI MAST TESScut    •    Stauffer et al. (2015)",fontsize=9.5,color=GRAY)
    fig.savefig(OUT/"mon1165.png",dpi=160)
    plt.close(fig)


if __name__=="__main__":
    draw_pair()
    draw_repeat()
