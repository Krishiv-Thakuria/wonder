"""Place the Mon-935 reversal within a field of young-star candidates."""
from astropy.time import Time
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import OUT
from localgaia import matched


def main():
    s=pd.read_csv(OUT/"population_strict.csv")
    q=s[s.n==12]
    dates=pd.read_csv(OUT/"matched_strict.csv")
    star=pd.read_csv(OUT/"membership_ids.csv")
    m=matched()
    focus=star.set_index("Seq").loc[5360]
    sep=60*np.hypot((m.ra-m.loc[5360].ra)*np.cos(np.deg2rad(m.loc[5360].dec)),m.dec-m.loc[5360].dec)
    g=m[(m.astrometric_params==95)&(m.unreliable_astrometry==False)&(m.visibility_periods_used>=12)&
        (m.ruwe<1.4)&(m.parallax_error<.15)&m.adjusted.notna()&(sep<20)&
        (abs(m.phot_g_mean_mag-focus.phot_g_mean_mag)<=1)&(m.index!=5360)]
    ink,gray,light="#132d42","#52677b","#e6edf0"
    hot,cool="#c04b25","#006961"
    fig=plt.figure(figsize=(11.7,8.9),facecolor="#fffefa")
    def text(x,y,t,sz=11,c=ink,bold=False):
        fig.text(x,y,t,fontsize=sz,color=c,weight="bold" if bold else "normal")
    def axis(pos):
        ax=fig.add_axes(pos,facecolor="#fffefa")
        ax.tick_params(axis="both",length=0,pad=6,labelcolor=gray,labelsize=9)
        ax.spines[:].set_visible(False)
        return ax
    text(.06,.956,"NGC 2264    /    OCTOBER 2018 – MARCH 2024    /    TWO WAVELENGTHS",10,cool,True)
    text(.058,.899,"Two stars stood out for opposite changes",23,ink,True)
    text(.06,.856,"149 stars have data at all 12 visits. At one end of the distribution, visible and infrared light move in opposite directions.",11,gray)
    ax=axis([.083,.548,.408,.215])
    bins=np.linspace(-1,1,21)
    ax.hist(q.rho,bins=bins,color="#7394a8",edgecolor="#fffefa")
    ax.set_xticks([-1,-.5,0,.5,1])
    ax.set_xlim(-1,1)
    ax.set_title("Rank correlation across visits",loc="left",color=ink,weight="bold",pad=14)
    ax.set_ylabel("Stars",color=gray)
    ax.text(-.966,ax.get_ylim()[1]*.81,"Mon-1074 and\nMon-935",color=hot,fontsize=10,weight="bold")
    ax.plot([-.89,-.89],[3,ax.get_ylim()[1]*.71],lw=1,color=hot)
    ax.hist(q[q.rho<-.8].rho,bins=bins,color=hot,edgecolor="#fffefa")
    ax=axis([.565,.548,.385,.215])
    ax.hist(g.adjusted.clip(.901,1.899),bins=np.arange(.9,1.915,.025),color="#7394a8",edgecolor="#fffefa")
    ax.axvline(focus.adjusted,c=hot,lw=2)
    ax.set_xlim(.89,1.91)
    ax.text(1.093,ax.get_ylim()[1]*.79,"Mon-935",weight="bold",color=hot)
    ax.set_title("Distance check for Mon-935",loc="left",color=ink,weight="bold",pad=14)
    ax.set_ylabel("Stars",color=gray)
    text(.073,.488,"−1 means opposite and +1 means together.",10,gray)
    text(.565,.488,"Corrected parallax (mas). End bins include outliers.",10,gray)
    text(.06,.419,"The same two filters, different histories",15,ink,True)
    text(.06,.382,"Each point compares a visit with October 2018 in the same filter. Higher on the page means brighter.",10.5,gray)
    for i,(seq,n) in enumerate([(5360,935),(3807,1074)]):
        d=dates[dates.seq==seq].sort_values("mjd")
        time=Time(d.mjd.values,format="mjd").decimalyear
        ax=axis([.083+i*.47,.13,.397,.192])
        ax.grid(axis="y",color=light)
        for col,c,lab in [("w2",hot,"Infrared"),("r",cool,"Visible red")]:
            flux=100*10**(-.4*(d[col]-d[col].iloc[0]))
            ax.plot(time,flux,lw=1.8,c=c,marker="o",ms=5,label=lab)
        ax.set_title(f"Mon-{n}",loc="left",pad=9,color=ink,weight="bold",fontsize=11)
        ax.set_ylim(20,185)
        ax.set_yticks([25,50,75,100,125,150,175],[str(i)+"%" for i in [25,50,75,100,125,150,175]])
        if not i:
            ax.legend(ncols=2,frameon=False,loc="upper right",bbox_to_anchor=(1.025,1.24),fontsize=9)
    text(.06,.057,"The parallax panel uses 336 nearby census stars of similar brightness. Mon-935 could lie behind the cluster.",10,gray)
    text(.06,.028,"ZTF DR24  •  NASA NEOWISE  •  ESA Gaia DR4  •  Lines connect visits and do not resolve the intervening changes.",9,gray)
    fig.savefig(OUT/"population.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()
