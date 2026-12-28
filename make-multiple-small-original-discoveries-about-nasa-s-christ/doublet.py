"""Search TESS visits at Mon-21 for two well separated minima with a recovery."""
import numpy as np
import pandas as pd
from astropy.time import Time
from common import tess,OUT
from blink import lc,write_csv

SECTORS=[6,33,87,111]
APERTURES=["core","weighted","aperture","annulus"]


def series(sec):
    q=lc(tess(21,sec))
    # Half-hour medians on a uniform grid. Gaps remain missing.
    slot=np.floor(q.t*48).astype(int)
    h=q.groupby(slot)[APERTURES].median().reindex(range(slot.min(),slot.max()+1))
    return (h.index.to_numpy()+.5)/48,100*(h/h.median()-1)


def scores(values,seps=range(18,23),width=4):
    # Four consecutive edges of the W, with no smooth-baseline subtraction.
    # Bin means centered on half-hour boundaries. For 4h windows retain >=6 bins.
    x=np.asarray(values)
    finite=np.isfinite(x)
    f=np.r_[0,np.cumsum(np.nan_to_num(x))]
    count=np.r_[0,np.cumsum(finite)]
    n=count[2*width:]-count[:-2*width]
    y=(f[2*width:]-f[:-2*width])/np.maximum(n,1)
    y[n<np.ceil(1.5*width)]=np.nan
    z=np.full(len(x),np.nan)
    z[width:len(x)-width+1]=y
    best=np.full(len(x),-np.inf)
    sep=np.zeros(len(x),int)
    for step in seps:
        # step hours between minima = step half-hour bins per edge
        a,b,c,d,e=[np.roll(z,j*step) for j in [2,1,0,-1,-2]]
        s=np.minimum.reduce([a-b,c-b,c-d,e-d])
        s[:2*step]=s[-2*step:]=np.nan
        # Exclude any full two-hour gap between the outer windows.
        missing=count[4:]-count[:-4]==0
        pref=np.r_[0,np.cumsum(missing)]
        i=np.arange(len(x))
        bad=pref[np.clip(i+2*step-3,0,len(pref)-1)]-pref[np.maximum(0,i-2*step)]
        s[bad>0]=np.nan
        improve=s>best
        sep[improve]=step
        best[improve]=s[improve]
    best[~np.isfinite(best)]=np.nan
    return best,sep


def inspect():
    rows=[]
    for sec in SECTORS:
        t,h=series(sec)
        for col in APERTURES:
            for width in [3,4,5]:
                for label,g in [("historical",range(18,23)),("wide",range(12,31))]:
                    score,sep=scores(h[col],g,width)
                    live=np.isfinite(score)
                    j=np.nanargmax(score)
                    cen=t[j]-.25/24
                    rows.append(dict(sector=sec,aperture=col,width_h=width,search=label,
                                     available_centers=int(live.sum()),center_btjd=cen,
                                     center_date=Time(cen+2457000,format="jd",scale="tdb").isot,
                                     sep_h=sep[j],weakest_rise_pct=score[j]))
    return write_csv(rows,"double_search")


def templates():
    # Stauffer et al. (2015), Table 3, centers differenced and widths as sigmas in days.
    q=pd.read_csv(OUT/"pair.csv")
    row=q[(q.flux=="core")&(q.degree==2)].iloc[0]
    return {"2008 A":(.76,.17,.17,10,7),"2008 E":(.87,.16,.15,10,4),
            "2011 H":(.82,.34,.29,1.5,10),
            "2026 fit":(row.separation_h/24,row.sigma1_h/24,row.sigma2_h/24,
                        row.relative_amp1,row.relative_amp2)}


def inject():
    # Test every available center, shifting within 2 hours to allow for discretization.
    rows=[]
    for sector in SECTORS:
        t,h=series(sector)
        flux=h.core.values
        original=scores(flux)[0]
        safe=np.flatnonzero(np.isfinite(original))
        local=safe[:,None]+np.arange(-4,5)
        assert local.min()>=0 and local.max()<len(flux)
        for name,(span,s1,s2,d1,d2) in templates().items():
            for scale in [.5,1.]:
                # Evaluate one injection at a time. Avoid interpolation of data gaps.
                recovery=[]
                for i in safe:
                    dt=t-t[i]+.25/24
                    delta=d1*np.exp(-.5*((dt+span/2)/s1)**2)+d2*np.exp(-.5*((dt-span/2)/s2)**2)
                    score,_=scores(flux-scale*delta)
                    recovery.append(np.nanmax(score[i-4:i+5]))
                result=np.array(recovery)
                rows.append(dict(sector=sector,template=name,scale=scale,n=len(safe),
                                 median=np.median(result),fraction_2=np.mean(result>=2),
                                 fraction_2p8=np.mean(result>=2.8),
                                 original_2=np.mean(np.nanmax(original[local],axis=1)>=2)))
    return write_csv(rows,"double_injections")


def null_scores(x,seed,draws=5000,block=100):
    """Compare maxima with a random-phase spectrum for each segment.

    Split at gaps of two hours or more. Short gaps are interpolated only for
    computing the spectrum, then masked again. Mirror to remove periodic jumps.
    """
    good=np.isfinite(x)
    idx=np.flatnonzero(good)
    rng=np.random.default_rng(seed)
    stretches=np.split(idx,np.flatnonzero(np.diff(idx)>=5)+1)
    components=[]
    for group in stretches:
        ix=np.arange(group.min(),group.max()+1)
        y=np.interp(ix,group,x[group])
        f=np.fft.rfft(np.r_[y,y[::-1]])
        components.append((ix,f))
    valid=np.column_stack([np.isfinite(scores(x,[j])[0]) for j in range(18,23)])
    peaks=[]
    for k in range(0,draws,block):
        n=min(block,draws-k)
        fake=np.zeros((n,len(x)))
        for ix,f in components:
            ph=rng.uniform(-np.pi,np.pi,(n,len(f)))
            ph[:,[0,-1]]=0
            fake[:,ix]=np.fft.irfft(f[None,:]*np.exp(1j*ph),axis=1)[:,:len(ix)]
        fake[:,~good]=0
        c=np.pad(np.cumsum(fake,axis=1),((0,0),(1,0)))
        count=np.r_[0,np.cumsum(good)]
        avg=np.zeros_like(fake)
        avg[:,4:len(x)-3]=(c[:,8:]-c[:,:-8])/np.maximum(1,count[8:]-count[:-8])
        best=np.full(n,-np.inf)
        for j,step in enumerate(range(18,23)):
            i=np.flatnonzero(valid[:,j])
            if not len(i):
                continue
            a,b,c0,d,e=[avg[:,i+u*step] for u in [2,1,0,-1,-2]]
            score=np.minimum.reduce([a-b,c0-b,c0-d,e-d])
            best=np.maximum(best,score.max(axis=1))
        peaks.extend(best)
    return np.array(peaks)


def simulations():
    print(inject().query("scale==1").round(3).to_string(index=False))
    obs=[]
    random=[]
    rows=[]
    for sector in SECTORS:
        _,h=series(sector)
        obs.append(np.nanmax(scores(h.core.values)[0]))
        random.append(null_scores(h.core.values,26000+sector))
    for sector,x,z in zip([*SECTORS,"all"],[*obs,max(obs)],[*random,np.max(random,axis=0)]):
        rows.append(dict(sector=sector,observed=x,draws=len(z),at_least=int((z>=x).sum()),
                         median=np.median(z),q95=np.percentile(z,95),q99=np.percentile(z,99)))
    histogram,edges=np.histogram(np.max(random,axis=0),bins=np.arange(-5,20.25,.25))
    assert histogram.sum()==len(random[0])
    write_csv(dict(left_pct=edges[:-1],count=histogram),"double_histogram")
    print(write_csv(rows,"double_surrogates").round(3).to_string(index=False))


if __name__=="__main__":
    print(inspect().query("width_h==4").round(3).to_string(index=False))
    simulations()
