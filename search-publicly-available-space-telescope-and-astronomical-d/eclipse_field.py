"""Difference images and timing audit of the 48184317 / 1174761001 field."""
from astropy.io import fits
from astropy.wcs import WCS
from eclipse import *
from products import url
from common import fetch,C
from field import target
from archive import cone

def positions(w,mid):
    cat=cone(target(WD,102))
    sel=['6205135244777941504','6205135244777941760','6205135244773951232']
    stars=cat.set_index('source_id').loc[sel].copy()
    dt=2000+(mid+5455)/365.25-2016
    ra=stars.ra+dt*stars.pmra/3.6e6/np.cos(np.radians(stars.dec))
    dec=stars.dec+dt*stars.pmdec/3.6e6
    return np.column_stack(w.world_to_pixel_values(ra.to_numpy(),dec.to_numpy()))


def check(s,tic,t0,p):
    name=filenames(s)[tic].replace('_lc.','_tp.')
    path=fetch(C/'tpf'/name,url(name),fits=True,interval=1)
    with fits.open(path) as h:
        w=WCS(h[2].header,naxis=2)
        d=h[1].data
        t=d['TIME']
        good=(d['QUALITY']==0)&np.isfinite(t)
        ph=abs(((t-t0)/p+.5)%1-.5)
        off=(ph>.08)&(ph<.17)&good
        on=(ph<.017)&good
        out=np.nanmean(d['FLUX'][off],axis=0)
        diff=out-np.nanmean(d['FLUX'][on],axis=0)
        coords=positions(w,np.nanmedian(t))
        x0,y0=coords[0]
        yy,xx=np.indices(diff.shape)
        core=(xx-x0)**2+(yy-y0)**2<2.7**2
        def centroid(a):
            wt=np.where(core,a-np.median(a[~core]),0.)
            return np.array([np.average(X,weights=wt) for X in (xx,yy)])
        lost=centroid(diff)
        distances=np.linalg.norm(coords-lost,axis=1)
        values=dict(sector=s,tic=tic,wd_px=distances[0],red_px=distances[1],field_px=distances[2],
                core_flux=out[core].sum(),
                loss=diff[core].sum(),on=on.sum(),off=off.sum())
    return values,diff,coords,lost


def measurements(t,y,t0,p,offset):
    cycles=(t-t0)/p-offset
    index=np.rint(cycles).astype(int)
    a=abs(cycles-index)
    rows=[]
    for k in np.unique(index):
        inside=(index==k)&(a<.017)
        out=(index==k)&(a>.08)&(a<.17)
        if inside.sum()>=3 and out.sum()>=12:
            rows.append((k,y[out].mean()-y[inside].mean()))
    return pd.Series(dict(rows))


def parity(data,t0,p,offset=0.):
    results=[]
    pairs=[]
    for (s,tic),(t,y,e,m) in zip(CASES,data):
        depths=measurements(t,y,t0,p,offset)
        a=depths[depths.index%2==0]
        b=depths[depths.index%2==1]
        delta=b.mean()-a.mean()
        err=np.hypot(a.sem(),b.sem())
        b.index=b.index-1
        matched=(b-a).dropna()
        pairs.extend(matched)
        results.append(dict(tic=tic,sector=s,n=len(depths),odd_deeper=delta,err=err,
                            pairs=len(matched),paired=matched.mean(),paired_err=matched.sem()))
    return pd.DataFrame(results),np.array(pairs)


def parity_checks(data,t0,p):
    offsets,pairs=parity(data,t0,p)
    rng=np.random.default_rng(31415)
    trials=100000
    extreme=0
    for _ in range(trials//1000):
        draws=(1.-2.*rng.integers(2,size=(1000,len(pairs))))@pairs
        extreme+=(abs(draws)>=abs(pairs.sum())).sum()
    print('odd minus even',len(pairs),pairs.mean(),pairs.std(ddof=1)/np.sqrt(len(pairs)),
          'two-tailed random sign p',(1+extreme)/(trials+1))
    for shift in [-.4,-.3,-.24,.24,.3,.4]:
        _,z=parity(data,t0,p,shift)
        print('off-phase',shift,z.mean(),z.std(ddof=1)/np.sqrt(len(z)))
    return offsets


def audit():
    d,data,t0,p=main()
    idx=np.where(d.sector<102)[0]
    _,(epoch,period),_,cov,_=fit_global(d.iloc[idx])
    n=d.cycle.iloc[-1]
    diff=(d.tref.iloc[-1]-epoch-n*period)
    err=np.sqrt(np.array([1,n])@cov@np.array([1,n])+d.epoch_err.iloc[-1]**2)
    print('prediction at S102 from earlier visits (s):',diff*86400,err*86400)
    print('parity')
    offsets=parity_checks(data,t0,p)
    print(offsets.round(5).to_string(index=False))
    rows=[check(s,tic,t0,p) for s,tic in CASES]
    imgs=pd.DataFrame([r[0] for r in rows])
    print(imgs.round(4).to_string(index=False))
    return d,data,t0,p,offsets,rows,imgs

if __name__=='__main__':audit()
