"""Two neighboring variables in the same ZTF red images."""
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates,gaussian_filter
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.time import Time
from astropy.io import fits
from astropy.wcs import WCS
from common import OUT
from exposures import IMAGE_DIR,url

INK="#142d48"
GREY="#455977"
PALETTE={5988:"#007171",6029:"#96462b"}
NAMES={5988:"V366 Mon",6029:"V585 Mon"}


def frame(row,zp,ra,dec):
    img,h=fits.getdata(IMAGE_DIR/url(row).split("/")[-1],header=True)
    yy,xx=np.mgrid[-30:31,-30:31]
    x,y=WCS(h).world_to_pixel_values(ra-xx/(3600*np.cos(np.deg2rad(dec))),dec+yy/3600)
    view=map_coordinates(img,[y,x],order=1,mode="constant",cval=np.nan)
    assert np.isfinite(view).all()
    rms=np.sqrt(max(0,3.2**2-h["SEEING"]**2))/2.355
    return gaussian_filter(view-np.median(view),rms)*10**(.4*(25-zp))


def render(z,d,h,m):
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY})
    fig=plt.figure(figsize=(11,8.8),facecolor="white")
    fig.text(.062,.941,"Similar timescales, different light curves",fontsize=22,weight="bold")
    fig.text(.062,.898,"V366 Mon and V585 Mon are only 22 arcseconds apart. They often fade at different times.",fontsize=12)
    src=z[z.fid==2].set_index("night")
    red=d[d.band==2].copy()
    red["t"]=red.night.map(src.obsjd)-2400000.5
    ra,dec=m.ra.mean(),m.dec.mean()
    for j,year in enumerate([2018,2019,2020,2026]):
        ax=fig.add_axes([.06+j*.228,.604,.215,.24])
        points=red[red.year==year]
        stamps=[frame(src.loc[x.night],x.zp,ra,dec) for x in points[points.seq==5988].itertuples()]
        im=np.median(stamps,axis=0)
        ax.imshow(np.arcsinh(im/10),origin="lower",cmap="magma",vmin=-.25,vmax=4.7)
        ax.axis("off")
        ax.set_title(f"{year} season",fontsize=12,weight="bold")
        for k,star in m.iterrows():
            x=(ra-star.ra)*3600*np.cos(np.deg2rad(dec))
            y=(star.dec-dec)*3600
            color="#a4fff3" if k==5988 else "#ffd6a0"
            ax.add_patch(Circle((x+30,y+30),5.8,fill=False,lw=1.1,edgecolor=color))
            mag=points[points.seq==k].mag.median()
            ax.text(.05,.885 if k==6029 else .06,f"{NAMES[k]}   {mag:.2f}",fontsize=10,
                    weight="bold",color=color,transform=ax.transAxes)
    fig.text(.07,.568,"ZTF red frames   /   North up, east left   /   Each square spans 61 arcsec   /   Numbers are median magnitudes",fontsize=10,color=GREY)
    ax=fig.add_axes([.102,.194,.845,.31])
    for k in NAMES:
        c=PALETTE[k]
        q=h[(h.seq==k)&(h.filterid==2)]
        a=red[red.seq==k]
        ax.scatter(q.t,q.mag,s=11,alpha=.43,color=c,edgecolors="none")
        ax.scatter(a.t,a.mag,s=44,marker="D",color=c,edgecolors="white",lw=.8,zorder=3,label=NAMES[k])
    ax.grid(axis="y",color="#e5eaf0")
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.invert_yaxis()
    years=np.arange(2018,2027)
    ax.set_xticks(Time([f"{y}-10-01" for y in years]).mjd,labels=[str(y) for y in years])
    ax.tick_params(length=0,pad=5)
    ax.set_ylabel("Red magnitude  (brighter up)")
    ax.legend(frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.50,-.092))
    fig.text(.071,.064,"Dots show nightly catalog values. Diamonds show new aperture measurements on the same 23 selected red frames.",fontsize=10)
    fig.text(.071,.032,"Zwicky Transient Facility via NASA/IPAC IRSA. The measurements do not establish a physical link between the stars.",fontsize=10,color=GREY)
    fig.savefig(OUT/"neighbors.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    from common import members
    from seasons import sample
    z=pd.concat([pd.read_csv(OUT/"exposures.csv"),pd.read_csv(OUT/"forecast.csv")],ignore_index=True)
    d=pd.read_csv(OUT/"neighbor_pair.csv")
    render(z,d[(~d.north)&(d.radius==2.5)],sample()[0],members().loc[[5988,6029]])
