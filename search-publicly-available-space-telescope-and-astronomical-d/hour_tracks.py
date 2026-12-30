"""Measure moving sources independently, then compare to JPL from TESS."""
from movers import centroid, HORIZ, StringIO, WCS, Time, fetch
from common import C
from controls import RESULT,plt,INK
from field import pixels,target
from astropy.io import fits
import numpy as np
import pandas as pd

# Choose brightening centers where evident, troughs for off-aperture sources.
CASES=[
    (250958851,92,3813.090,747,'Winchester'),
    (441357923,105,4208.941,139,'Juewa'),
    (299551824,109,4339.807,1665,'Gaby'),
    (471015361,94,3880.253,3747,'Belinskij'),
    (1469615674,92,3826.680,1504,'Lappeenranta'),
    (419448557,91,3777.829,2660,'Wasserman'),
    (151943470,94,3862.9895,15144,'Araas'),
]


def extract(tic,s,tc,num,name):
    with fits.open(pixels(target(tic,s))) as h:
        d=h[1].data
        w=WCS(h[2].header,naxis=2)
        t=d['TIME']
        dt=(t-tc)*24
        ok=(d['QUALITY']==0)&np.isfinite(t)
        # Independent sky subtraction, using the whole local image.
        ref=ok&(abs(dt)>8)&(abs(dt)<14)
        assert ref.sum()>=30
        raw=d['FLUX'].astype(float)+d['FLUX_BKG'].astype(float)
        bg=np.nanmedian(raw[ref],axis=0)
        # A later diagnostic reduces the impact of noisy stellar cores.
        # Keep both extractions for all fields.
        noise=raw[ref]-bg
        noise-=np.nanmedian(noise,axis=(1,2))[:,None,None]
        scatter=1.4826*np.nanmedian(abs(noise),axis=0)
        scatter=np.maximum(scatter,np.nanmedian(scatter))
        frames,observed,whitened,jd,hours=[],[],[],[],[]
        for hour in np.arange(-2,2.01,.5):
            group=ok&(abs(dt-hour)<.22)
            if group.sum()<6:continue
            stamp=np.nanmedian(raw[group],axis=0)-bg
            frames.append(stamp-np.nanmedian(stamp))
            observed.append(centroid(stamp))
            whitened.append(centroid((stamp-np.nanmedian(stamp))/scatter))
            b=np.median(t[group]-d['TIMECORR'][group])+2457000
            jd.append(Time(b,format='jd',scale='tdb').utc.jd)
            hours.append(np.median(dt[group]))
    path=C/f'jpl/hour_{tic}_{num}.txt'
    params={'format':'text','COMMAND':f"'{num};'",'CENTER':"'@-95'",'MAKE_EPHEM':'YES',
        'EPHEM_TYPE':'OBSERVER','TLIST':"'"+','.join('%.9f'%x for x in jd)+"'",
        'QUANTITIES':"'1,3,9'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','EXTRA_PREC':'YES'}
    text=fetch(path,HORIZ,params=params,interval=2.).read_text()
    data=text.partition('$$SOE')[2].partition('$$EOE')[0]
    if not data.strip():raise ValueError(text[:400])
    tab=pd.read_csv(StringIO(data),header=None)
    assert len(tab)==len(jd)
    px,py=w.world_to_pixel_values(tab[3].to_numpy(),tab[4].to_numpy())
    x,y=np.transpose(observed)
    ra,dec=w.pixel_to_world_values(x,y)
    dist=np.hypot((ra-tab[3])*np.cos(np.deg2rad(dec)),dec-tab[4])*3600
    xw,yw=np.transpose(whitened)
    raw_ra,decw=w.pixel_to_world_values(xw,yw)
    dx=raw_ra-tab[3].to_numpy()
    distw=np.hypot(dx*np.cos(np.deg2rad(decw)),decw-tab[4])*3600
    rev=np.hypot((raw_ra-tab[3].to_numpy()[::-1])*np.cos(np.deg2rad(decw)),
                decw-tab[4].to_numpy()[::-1])*3600
    height,width=frames[0].shape
    inside=(px>=0)&(px<=width-1)&(py>=0)&(py<=height-1)
    out=pd.DataFrame(dict(tic=tic,sector=s,object=num,name=name,btjd=tc,hours=hours,
                   utc_jd=jd,x=x,y=y,x_jpl=px,y_jpl=py,inside=inside,
                   separation_arcsec=dist,x_scaled=xw,y_scaled=yw,scaled_arcsec=distw,
                   reversed_arcsec=rev,ra=ra,dec=dec,ra_jpl=tab[3],dec_jpl=tab[4]))
    print(tic,name,np.round([np.median(v) for v in (dist,distw,rev)],2),np.round(distw.values,1),flush=True)
    return out,frames


def main():
    fig,axes=plt.subplots(2,4,figsize=(13,7.65),dpi=126)
    fig.subplots_adjust(left=.044,right=.956,bottom=.126,top=.767,wspace=.21,hspace=.52)
    fig.text(.045,.916,'Seven moving objects in the long-dip sample',fontsize=23,color=INK,weight='bold')
    fig.text(.045,.847,'TESS difference images at the central exposure group. Each series spans four hours.',fontsize=13,color=INK)
    tabs=[]
    for ax,c in zip(axes.flat,CASES):
        tab,frames=extract(*c)
        tabs.append(tab)
        im=frames[len(frames)//2]
        scale=np.percentile(im,99)
        ax.imshow(im,cmap='magma',origin='lower',vmin=-.15*scale,vmax=1.6*scale)
        ax.plot(tab.x_jpl,tab.y_jpl,color='#02e7f5',lw=1.5)
        ax.scatter(tab.x_scaled,tab.y_scaled,s=40,facecolor='none',edgecolor='white',lw=1)
        ax.set(xlim=(-.5,im.shape[1]-.5),ylim=(-.5,im.shape[0]-.5),xticks=[],yticks=[])
        ax.set_title(f'({c[3]}) {c[4]}',fontsize=12,color=INK,weight='bold')
        ax.set_xlabel(f'TIC {c[0]}    /    S{c[1]}',color=INK,fontsize=10)
    ax=axes.flat[-1]
    ax.axis('off')
    for y,t,w in [(.85,'How to read the tracks','bold'),(.65,'White circles show positions','normal'),
                  (.54,'from noise-scaled images.','normal'),(.34,'Cyan lines trace predictions','normal'),
                  (.23,'from JPL Horizons.','normal')]:
        ax.text(.01,y,t,weight=w,color=INK,fontsize=10.6,transform=ax.transAxes)
    fig.text(.045,.038,'Some positions fall outside the image. The table includes all measurements and the initial unscaled estimates.',fontsize=11,color=INK)
    fig.savefig(RESULT/'hour_tracks.png')
    pd.concat(tabs).to_csv(RESULT/'hour_tracks.csv',index=False,float_format='%.13g')


if __name__=='__main__':main()
