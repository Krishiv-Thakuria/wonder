"""Sector-by-sector TESS aperture tests and localization using difference images."""
from heat_tess import *
from astropy.time import Time
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks

EVENT=60257.331


def extract(s):
    with fits.open(aperture(s)) as h:
        z=h[1].data
        use=(z['QUALITY']==0)&np.isfinite(z['TIME'])&np.isfinite(z['TIMECORR'])&np.isfinite(z['FLUX']).all(axis=(1,2))
        t=z['TIME'][use]+56999.5
        utc=Time(t-z['TIMECORR'][use],format='mjd',scale='tdb').utc.mjd
        cube=z['FLUX'][use].astype(float)
        w=WCS(h[2].header,naxis=2)
        x,y=map(float,w.world_to_pixel_values(RA,DEC))
    iy,ix=np.indices(cube.shape[1:])
    rr=np.hypot(ix-x,iy-y)
    sky=np.median(cube[:,rr>4],axis=1)
    cube-=sky[:,None,None]
    data=dict(sector=s,t=t,utc=utc,sky=sky)
    for name,radius in [('core',1.15),('flux',1.65),('wide',2.2)]:
        data[name]=cube[:,rr<=radius].sum(axis=1)
    d=pd.DataFrame(data)
    # Drop only the highest sky backgrounds in each sector.
    top=np.median(sky)+6*1.4826*np.median(abs(sky-np.median(sky)))
    good=(sky<top)&(abs(sky)<1e5)
    return d[good].reset_index(drop=True),cube[good],x,y,w


def difference(cube,on,off,x,y,w):
    image=np.median(cube[off],axis=0)-np.median(cube[on],axis=0)
    iy,ix=np.indices(image.shape)
    rad=np.hypot(ix-x,iy-y)
    sky=image[rad>3.]
    image-=np.median(sky)
    noise=1.4826*np.median(abs(sky-np.median(sky)))
    yp,xp=np.unravel_index(image.argmax(),image.shape)
    # Signed flux within two pixels of the target for the centroid.
    wt=np.where(rad<2.,image,0.)
    xc=(ix*wt).sum()/wt.sum()
    yc=(iy*wt).sum()/wt.sum()
    ra,dec=w.pixel_to_world_values(xc,yc)
    out=dict(on=int(on.sum()),off=int(off.sum()),x=x,y=y,peak_x=xp,peak_y=yp,peak=image.max(),noise=noise,
            cx=xc,cy=yc,offset_pix=np.hypot(xc-x,yc-y),east=(ra-RA)*3600*np.cos(np.deg2rad(DEC)),
            north=(dec-DEC)*3600,drop=wt.sum())
    return out,image


def bins(d):
    # Use consecutive 30 minute intervals.
    t=d.groupby(np.floor(d.t*48)).agg(t=('t','median'),utc=('utc','median'),sky=('sky','median'),
                core=('core','median'),flux=('flux','median'),wide=('wide','median'),n=('utc','size'))
    t=t[t.n>=max(1,np.floor(.5*t.n.median()))].reset_index(drop=True)
    t['sector']=d.sector.iloc[0]
    t['relative']=t.flux/t.flux.median()
    return t


def run():
    tables=[]
    changes=[]
    rows=[]
    images={}
    for s in sorted(sectors()):
        d,c,x,y,w=extract(s)
        b=bins(d)
        tables.append(b)
        v=b.relative.to_numpy()
        l=LombScargle(b.t,v)
        fr,pow=l.autopower(minimum_frequency=.13,maximum_frequency=6.,samples_per_peak=20)
        inds=find_peaks(pow)[0]
        k=inds[pow[inds].argsort()[::-1][:3]]
        rows.append(dict(sector=s,n=len(d),bins=len(b),first_mjd=b.utc.min(),last_mjd=b.utc.max(),
                         q05=b.relative.quantile(.05),q95=b.relative.quantile(.95),
                         peak_days=1/fr[k[0]],power=pow[k[0]],second_days=1/fr[k[1]],third_days=1/fr[k[2]]))
        # Locate the typical loss of light independently of specific dates.
        on=(d.flux<d.flux.quantile(.10)).to_numpy()
        off=(d.flux>d.flux.quantile(.80)).to_numpy()
        r,im=difference(c,on,off,x,y,w)
        changes.append(dict(sector=s,selection='decile',**r))
        images[str(s)]=im
        if s==71:
            h=(d.utc.to_numpy()-EVENT)*24
            on=abs(h)<=.8
            off=(abs(h)>=10)&(abs(h)<=20)
            r,im=difference(c,on,off,x,y,w)
            changes.append(dict(sector=s,selection='ztf',**r))
            images['ztf']=im
            for aperture_name in ['core','flux','wide']:
                yval=d[aperture_name].to_numpy()
                print('event',aperture_name,np.median(yval[on]),np.median(yval[off]),
                     1-np.median(yval[on])/np.median(yval[off]))
            print('lowest half-hour bins',b.nsmallest(5,'flux').round(5).to_string(index=False))
    q=pd.DataFrame(changes)
    a=pd.DataFrame(rows)
    print(a.round(5).to_string(index=False))
    print(q.round(3).to_string(index=False))
    a.to_csv(FIG/'sectors.csv',index=False,float_format='%.11g')
    q.to_csv(FIG/'localization.csv',index=False,float_format='%.10g')
    pd.concat(tables).to_csv(FIG/'half_hours.csv',index=False,float_format='%.12g')
    np.savez(OUT/'images.npz',**images)


if __name__=='__main__':run()
