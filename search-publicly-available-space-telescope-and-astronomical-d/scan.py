"""Two-sided search for isolated interruptions in TESS starlight.

All times BTJD. Positive scores denote dimming. The statistic is a ranking,
not a Gaussian significance. SAP and PDC share the same photons.
"""
import argparse
import json
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from common import O, C
from download import sample

WIDTHS = (2, 4, 8, 16, 32)
CUT = 7.5
RESULTS = O/"scan"
RESULTS.mkdir(exist_ok=True)


def read(path):
    with fits.open(path, memmap=False) as hd:
        d = hd[1].data
        main, info = hd[0].header, hd[1].header
        meta = dict(tic=main['TICID'], sector=main['SECTOR'], camera=main['CAMERA'],
                    ccd=main['CCD'], crowd=info['CROWDSAP'], fraction=info['FLFRCSAP'])
        t = d['TIME'].astype(float)
        cad = d['CADENCENO'].astype(int)
        ok = (d['QUALITY']==0) & np.isfinite(t)
        f = np.array([d['SAP_FLUX'], d['PDCSAP_FLUX']],float)
        e = np.array([d['SAP_FLUX_ERR'], d['PDCSAP_FLUX_ERR']],float)
        ok &= (np.isfinite(f) & np.isfinite(e) & (e>0)).all(axis=0)
    return meta,t,cad,ok,f,e


def sums(x):
    z = np.empty((len(x),x.shape[1]+1))
    z[:,0] = 0
    np.cumsum(x, axis=1, out=z[:,1:])
    return z


def windows(cad, ok, k):
    # Require the entire context, including both baselines and guards.
    b,g = max(16,k), max(2,k//2)
    a = b+g
    n = 2*a+k
    bad = np.r_[0,np.cumsum(~ok)]
    valid = (bad[n:]==bad[:-n]) & (cad[n-1:]-cad[:1-n]==n-1)
    return b,a,np.flatnonzero(valid)


def mad(x):
    mid = np.median(x,axis=-1,keepdims=True)
    return 1.4826022185*np.median(abs(x-mid),axis=-1)


def stats(p, v, ix, k, b, a):
    # Difference of adjacent baselines and the event. Propagate the formal
    # uncertainties of the three means with their actual coefficients.
    def mean(prefix,start,w):
        return (prefix[:,start+w]-prefix[:,start])/w
    i=ix+a
    j=ix+2*a+k-b
    l=mean(p,ix,b)
    r=mean(p,j,b)
    ref=(l+r)/2
    delta=ref-mean(p,i,k)
    var=mean(v,i,k)/k+(mean(v,ix,b)+mean(v,j,b))/(4*b)
    noise=np.sqrt(np.maximum(var,1e-20))
    z=delta/noise
    # One robust overdispersion estimate per light curve, stream and width.
    scale=np.maximum(1.,mad(z))[:,None]
    return delta,noise*scale,ref,l-r,scale


def analyze(path):
    meta,t,cad,ok,f,e=read(path)
    meta.update(good=int(ok.sum()),total=len(t))
    if ok.sum()<500:
        return dict(meta=meta,events=[],widths=[])
    m=np.median(f[:,ok],axis=1)
    mederr=np.median(e[:,ok],axis=1)
    meta.update(sap=m[0],pdc=m[1],sap_err=mederr[0],pdc_err=mederr[1])
    p=sums(np.where(ok,f,0))
    v=sums(np.where(ok,e**2,0))
    events=[]
    widths=[]
    for k in WIDTHS:
        b,a,ix=windows(cad,ok,k)
        if len(ix)<100:
            continue
        delta,sig,ref,imb,scale=stats(p,v,ix,k,b,a)
        z=delta/sig
        # Same decision surface for the reflected control.
        dims=z.min(axis=0)
        bright=(-z).min(axis=0)
        widths.append(dict(k=k,tests=len(ix),dim=dims.max(),bright=bright.max(),
                       s_sap=scale[0,0],s_pdc=scale[1,0],noise=np.median(sig[0])))
        for sign,score in ((1,dims),(-1,bright)):
            # Store the maximum per width plus all high excursions. Suppress
            # overlapping windows at this width before merging across widths.
            cand=np.flatnonzero(score>=min(CUT,score.max()))
            taken=[]
            for q in cand[np.argsort(-score[cand])]:
                start=int(ix[q]+a)
                if any(abs(start-x)<k for x in taken):
                    continue
                taken.append(start)
                y=sign*(ref[0,q]-f[0,start:start+k])
                dep=sign*delta[0,q]
                events.append(dict(sign=sign,score=score[q],k=k,start=start,
                    btjd=(t[start]+t[start+k-1])/2,cad=int(cad[start]),
                    sap_z=z[0,q]*sign,pdc_z=z[1,q]*sign,delta=dep,
                    pdc_delta=sign*delta[1,q],err=sig[0,q],base=ref[0,q],
                    wing=imb[0,q]/sig[0,q],
                    maxshare=y.max()/max(1.e-10,y.sum()),consistent=int((y>0).sum())))
    kept=[]
    for ev in sorted(events,key=lambda x:-x['score']):
        # Suppress overlapping boxes of the same sign (half-open intervals).
        if any(ev['sign']==u['sign'] and max(ev['start'],u['start']) <
               min(ev['start']+ev['k'],u['start']+u['k']) for u in kept):
            continue
        kept.append(ev)
    return dict(meta=meta,events=kept,widths=widths)


def dump(result,out):
    tmp=out.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, default=lambda x:x.item(), allow_nan=False))
    tmp.replace(out)


def summary(names):
    rows,events,widths=[],[],[]
    for name in names:
        path=RESULTS/(name+'.json')
        if not path.is_file():
            continue
        rec=json.loads(path.read_text())
        m=rec['meta']
        rows.append(m)
        key=dict(tic=m['tic'],sector=m['sector'])
        events.extend(dict(**key,**x) for x in rec['events'])
        widths.extend(dict(**key,**x) for x in rec['widths'])
    if not rows: return
    for label,tab in [('stats',rows),('events',events),('widths',widths)]:
        pd.DataFrame(tab).to_csv(O/(label+'.csv'),index=False)
    ev=pd.DataFrame(events)
    print("Scanned",len(rows),"products;",sum(r['tests'] for r in widths),"valid boxes")
    print(ev[ev.score>=CUT].groupby('sign').size())


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument('--watch',action='store_true',help='Wait for pending downloads')
    ap.add_argument('--summarize',action='store_true')
    opts=ap.parse_args()
    names=sample()['product'].tolist()
    if not opts.summarize:
        for i,name in enumerate(names):
            path=C/'lc'/name
            out=RESULTS/(name+'.json')
            if out.exists(): continue
            while opts.watch and not path.exists():
                time.sleep(8)
            if path.exists():
                dump(analyze(path),out)
                if (i+1)%100==0: print(i+1,flush=True)
    summary(names)
