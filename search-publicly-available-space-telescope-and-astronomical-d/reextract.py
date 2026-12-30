"""Re-extract the leading isolated dip in each flagged TIC on two sky masks."""
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
from common import C,O
from field import target,pixels
from download import lightcurve
from controls import RESULT,plt,INK,TEAL,ORANGE
from scan import mad


def selected():
    # Permit an audit of the published cut without a full survey download.
    p=O/'events.csv'
    e=pd.read_csv(p if p.exists() else RESULT/'isolated.csv')
    mask=(e.sign==1)&(e.score>=7.5)&(abs(e.wing)<6)&(e.maxshare<.75)
    return e[mask].sort_values('score',ascending=False).drop_duplicates('tic')


def fit_pointing(t,pos,flux,train):
    # Remove fast position-correlated changes using a robust model trained
    # outside the box, guards and both sidebands. Check linear/quadratic.
    z=(pos-np.median(pos[train],axis=0))/np.std(pos[train],axis=0)
    x,y=z.T
    A=np.column_stack([np.ones(len(t)),t,x,y,x*x,y*y,x*y])
    out=[]
    for n in (4,7):
        X=A[train,:n]
        v=flux[train]
        b=np.linalg.lstsq(X,v,rcond=None)[0]
        scale=max(1.e-4,mad(v-X@b))
        pars=least_squares(lambda b:X@b-v,b,loss="soft_l1",f_scale=scale).x
        out.append(flux-A[:,2:n]@pars[2:])
    return out


def reextract(row):
    t0,i,k=row.btjd,row.start,row.k
    field=target(row.tic,row.sector)
    b,g=max(16,k),max(2,k//2)
    window=b+g
    def loss(v,ix=i):
        return np.mean(v[ix-window:ix-g])*.5+np.mean(v[ix+k+g:ix+k+window])*.5-np.mean(v[ix:ix+k])
    with fits.open(lightcurve(field['product'])) as h,fits.open(pixels(field)) as hd:
        a=h[1].data
        d=hd[1].data
        assert np.array_equal(d['CADENCENO'],a['CADENCENO'])
        ap=(hd[2].data.astype(int)&2)>0
        sky=(hd[2].data.astype(int)&4)>0
        raw=d['FLUX'].astype(float)+d['FLUX_BKG'].astype(float)
        t=d['TIME'].astype(float)
        # Use full-precision cadence times even with the published event CSV.
        t0=float((a['TIME'][i]+a['TIME'][i+k-1])/2)
        sap=a['SAP_FLUX'].astype(float)
        bkg=a['SAP_BKG'].astype(float)
        pos=np.column_stack([a['POS_CORR1'],a['POS_CORR2']]).astype(float)
        crowd=h[1].header['CROWDSAP']
        ok=(d['QUALITY']==0)&np.isfinite(t+sap+bkg)&np.isfinite(pos).all(axis=1)
        ok &= np.isfinite(raw[:,ap]).all(axis=1)
        train=ok&(abs(t-t0)<1.)
        train[i-window:i+k+window]=False
        template=np.nanmedian(raw[train],axis=0)
        res=raw-template
        total=res[:,ap].sum(axis=1)
        def build(bg):
            out=np.full_like(sap,np.nan)
            valid=ok&np.isfinite(res[:,bg]).any(axis=1)
            out[valid]=total[valid]-ap.sum()*np.nanmedian(res[valid][:,bg],axis=1)+np.median(sap[train])
            return out
        med=build(~ap)
        alt=build(sky) if sky.sum() else np.full_like(sap,np.nan)
        lin,quad=fit_pointing(t-t0,pos,med,train)
        idx=[j for j in range(window,len(t)-window-k,2*window+k)
           if abs(t[j]-t0)>.5 and ok[j-window:j+window+k].all()]
        scatter=np.nanstd([loss(med,j) for j in idx],ddof=1)
        near=(abs(t-t0)<.25)&ok
        u=np.arange(len(t))
        on=(u>=i)&(u<i+k)
        assert abs(loss(sap)-row.delta)<.02
        side=((u>=i-window)&(u<i-g))|((u>=i+k+g)&(u<i+k+window))
        flux=np.median(sap[train])*crowd
        info=dict(tic=row.tic,sector=row.sector,btjd=t0,minutes=2*k,score=row.score,
             crowd=crowd,star_est=flux,sap=loss(sap),sky_rise=-loss(bkg),before_sky=loss(total),
             median_off=loss(med),median_sky=loss(alt),linear=loss(lin),quadratic=loss(quad),
             controls=len(idx),off_scatter=scatter,bright_over_base=np.nanmax(med[near])-np.median(med[train]),
             n_sky=sky.sum(),n_ap=ap.sum())
        local=pd.DataFrame(dict(minutes=(t[near]-t0)*1440,sap=sap[near],bkg=bkg[near],
                            med=med[near],lin=lin[near],quad=quad[near],dx=pos[near,0],
                            dy=pos[near,1],on=on[near],side=side[near]))
        return info,local


def study():
    rows,lc=[],{}
    for r in selected().itertuples():
        info,z=reextract(r)
        print(r.tic,r.sector,round(info['sap'],2),round(info['median_off'],2),
            round(info['linear'],2),round(info['quadratic'],2),round(info['off_scatter'],2),flush=True)
        rows.append(info)
        lc[r.tic]=z
    return pd.DataFrame(rows),lc


if __name__=='__main__':
    d,lc=study()
    d.to_csv(O/'pixel_checks.csv',index=False)
