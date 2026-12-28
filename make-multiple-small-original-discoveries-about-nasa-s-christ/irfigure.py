"""Compare the matched 12 visits and locate the extra W2 light in sky coordinates."""
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.time import Time
from scipy.ndimage import gaussian_filter

from w2phot import measurements, plan, path
from common import OUT
from colors import rho
from blink import write_csv


def stacked(images,k,visit):
    stamps=np.stack(images[k,visit])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        out=np.nanmedian(stamps,axis=0)
    out[np.isfinite(stamps).sum(axis=0)<2]=np.nan
    return out


def locate(images,early,late):
    a,b=[stacked(images,5360,visit) for visit in [early,late]]
    # Smooth with a ~3.2 arcsec Gaussian FWHM for localization only.
    diff=b-a
    weight=gaussian_filter(np.isfinite(diff).astype(float),1)
    s=gaussian_filter(np.nan_to_num(diff),1)/np.where(weight>.5,weight,np.nan)
    yy,xx=np.mgrid[-32:33,-32:33]*1.375
    r=np.hypot(xx,yy)
    # Identify the brightest positive residual within 15 arcsec of the target.
    i,j=np.unravel_index(np.nanargmax(np.where(r<15,s,np.nan)),s.shape)
    center=(r<=6)&np.isfinite(s)
    flux=s[center].clip(0)
    x0,y0=np.average(xx[center],weights=flux),np.average(yy[center],weights=flux)
    result=dict(early=early,late=late,n0=len(images[5360,early]),n1=len(images[5360,late]),
                peak_west_as=xx[i,j],peak_north_as=yy[i,j],peak_offset_as=r[i,j],
                center_west_as=x0,center_north_as=y0,center_offset_as=np.hypot(x0,y0),
                missing_core_pixels=np.sum((r<=6)&~np.isfinite(diff)))
    return result,[a,b,diff]


def plot(d,img,stamps):
    ink="#172f43"
    gray="#405c71"
    vis="#147292"
    w2="#ba4122"
    fig=plt.figure(figsize=(11,10),facecolor="#fdfcf9")
    def label(x,y,t,c=ink,sz=11,bold=False,align="left"):
        fig.text(x,y,t,color=c,size=sz,fontweight="bold" if bold else "normal",ha=align)
    label(.067,.952,"MON-935     /     NGC 2264 FIELD     /     NASA NEOWISE  +  ZTF",vis,10,True)
    label(.064,.898,"Less visible light, more infrared",sz=26,bold=True)
    label(.067,.856,"Between October 2019 and October 2021, the visible red light fell to 41% while infrared reached 162%.",sz=11.8)
    ax=fig.add_axes([.097,.511,.84,.283],facecolor="#fdfcf9")
    time=Time(d.mjd.values,format="mjd").decimalyear
    for y in [2,6]:
        ax.axvspan(time[y]-.095,time[y]+.095,color="#eeddbf",alpha=.55,lw=0)
    for col,c,name in [("w2",w2,"Infrared   /   4.6 μm"),("r",vis,"Visible red")]:
        f=10**(-.4*(d[col]-d[col].iloc[2])).to_numpy()
        spread=10**(.4*d[col+"_mad"].to_numpy())
        ax.errorbar(time,f,yerr=[f*(1-1/spread),f*(spread-1)],color=c,lw=2,
                    capsize=3,marker="o",markersize=7,markeredgecolor="#fdfcf9",label=name,zorder=3)
    frame_flux=10**(-.4*(img.diff_mag-img[img.visit==2].diff_mag.median()))
    ax.scatter(Time(img.mjd.values,format="mjd").decimalyear,frame_flux,s=34,marker="x",
               lw=1.1,color="#682722",label="Direct image readings",zorder=4,alpha=.8)
    ax.set_xlim(2018.58,2024.42)
    ax.set_ylim(.14,1.95)
    ax.set_yticks([.25,.5,.75,1,1.25,1.5,1.75],["25%","50%","75%","100%","125%","150%","175%"])
    ax.grid(axis="y",color="#e0e7e9",zorder=0)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7,labelcolor=gray)
    ax.legend(ncols=3,loc="lower left",bbox_to_anchor=(-.005,1.005),borderaxespad=0,
              frameon=False,fontsize=10,labelcolor=ink)
    label(.067,.446,"October 2019 = 100% in each band. Bars show the spread within visits. Visible points summarize nights within 28 days.",gray,10)
    label(.067,.402,"The same patch of sky at 4.6 μm",sz=14,bold=True)
    label(.067,.374,"Each view combines four exposures. The ring marks the star’s catalog position. North is up and east is left.",gray,10)
    a,b,diff=stamps
    peak=np.nanmax(b[28:37,28:37])
    for index,(c,title,data) in enumerate(zip([.21,.5,.79],["October 2019","October 2021","Later − earlier"],stamps)):
        ax=fig.add_axes([c-.121,.093,.242,.24])
        ax.set_facecolor("#e1e5e8")
        if index==2:
            ax.imshow(data,origin="lower",cmap="RdBu_r",vmin=-.55*peak,vmax=.55*peak)
            ring="#152634"
        else:
            ax.imshow(np.arcsinh(data/peak*6),origin="lower",cmap="magma",vmin=-.15,vmax=2.5)
            ring="#68f3ea"
        ax.set(xlim=(6,58),ylim=(6,58))
        ax.add_patch(plt.Circle((32,32),6.3,ec=ring,fill=False,lw=1.15))
        ax.set_axis_off()
        if not index:
            ax.plot([9,9+15/1.375],[10,10],c="white",lw=1.5)
            ax.text(9,11.5,"15″",color="white",fontsize=9)
        label(c,.344,title,ink,11,True,"center")
    label(.067,.055,"The first two panels share a scale. Red in the difference image means a gain, blue a loss. Gray pixels lack coverage.",gray,10)
    label(.067,.027,"NASA / JPL-Caltech / NEOWISE via IRSA   •   Zwicky Transient Facility DR24   •   Lines connect sparse visits.",gray,9)
    fig.savefig(OUT/"infrared.png",dpi=160)
    plt.close(fig)


def main(partial=False):
    grid=plan()
    if partial:
        grid=grid[[path(z)[0].is_file() for z in grid.itertuples()]]
    measured,_,images=measurements(grid)
    ir=measured[(measured.seq==5360)&(measured.config==0)]
    points=pd.read_csv(OUT/"ir_matched.csv")
    d=points[points.seq==5360].reset_index(drop=True)
    results=[]
    for i,j in [(1,5),(2,6),(3,7)]:
        if (5360,j) not in images:
            continue
        result,img=locate(images,i,j)
        results.append(result)
        if i==2:
            plot(d,ir,img)
    print(pd.DataFrame(results).round(3).to_string(index=False))
    if not partial:
        assert len(results)==3
        write_csv(results,"w2_positions")
        cmp=ir.groupby("visit").diff_mag.agg(["size","median","std"]).join(d[["date","r","w2"]])
        print("Aperture vs optical",rho(cmp["median"],cmp.r))
        print("Aperture vs profile fit",rho(cmp["median"],cmp.w2))
        write_csv(cmp.reset_index(),"w2_repeat")


if __name__=="__main__":
    main()
