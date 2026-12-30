"""Re-run the full periodic search on injected and shuffled real photometry."""
import argparse
import json
import time
import numpy as np
import pandas as pd
from scan import sample,read,windows,stats,sums,dump,C,O,CUT
from periodic import prepare,fold

D=O/'validate'
D.mkdir(exist_ok=True)
PERIOD_CUT=8.
DEPTHS=(.025,.05,.10,.25,.50)
N_NULL=3


def scramble(x,rng):
    # Permute roughly one-hour segments intact. Do not mix between sectors.
    n=len(x)//15
    chunks=x[:n*15].reshape(n,15,2)
    return np.concatenate([chunks[rng.permutation(n)].reshape(-1,2),x[n*15:]])


def one_trial(t,cad,ok,f,e,period,zero,duration,loss):
    # Integrate a floating-phase rectangular transit over two-minute exposures.
    dist=np.abs((t-zero+period/2)%period-period/2)*1440
    fraction=np.where(ok,np.clip((duration/2+1-dist)/2,0,1),0.)
    y=f.copy()
    y[0]-=fraction*loss
    r=fold(prepare(t,cad,ok,y,e))
    value,p,phase,k,n=r[r[:,0,0].argmax(),0]
    # The FFA reports the total slope on the nominal cadence grid. Require
    # less than one box of cumulative drift over the full observed span.
    drift=abs(p/360-period)/period*np.ptp(t[ok])*1440
    return dict(score=value,peak=p/360,drift=drift,recovered=bool(drift<duration and value>=PERIOD_CUT))


def validate(path):
    meta,t,cad,ok,f,e=read(path)
    tic,sector=meta['tic'],meta['sector']
    rng=np.random.default_rng([20261230,tic,sector])
    key=dict(tic=tic,sector=sector)
    if ok.sum()<500:
        return {**key,'status':'insufficient'}
    crowd=meta['crowd']
    flux=np.median(f[0,ok])*crowd
    # Apply the same instrument aperture loss to the processed series,
    # scaled by its aperture correction in electrons per second.
    frac=meta['fraction']
    if not (0<crowd<=1 and 0<frac<=1 and flux>0):
        return {**key,'status':'invalid_flux'}
    # Single-event response at exact templates with frozen background and
    # overdispersion. Count every possible time, including unusable windows.
    single=[]
    p=sums(np.where(ok,f,0))
    v=sums(np.where(ok,e**2,0))
    for k in (2,4,8,16):
        b,a,ix=windows(cad,ok,k)
        if len(ix)<100:continue
        delta,noise,*_=stats(p,v,ix,k,b,a)
        baseline=np.min(delta/noise,axis=0)>=CUT
        for depth in (.1,.25,.5,.9):
            corrected=delta+np.array([1,1/frac])[:,None]*depth*flux
            hit=(np.min(corrected/noise,axis=0)>=CUT)&~baseline
            single.append(dict(minutes=2*k,depth=depth,usable=len(ix),tested=int(cad[-1]-cad[0]+1),
                               recovered=int(hit.sum())))
    # Draw a period and phase once per observation. Same geometry across depths.
    P=np.exp(rng.uniform(np.log(2.5/24),np.log(2.3)))
    t0=t[ok].min()+rng.uniform(0,P)
    duration=int(rng.choice([4,8]))
    inj=[dict(depth=depth,**one_trial(t,cad,ok,f,e,P,t0,duration,depth*flux)) for depth in DEPTHS]
    x=prepare(t,cad,ok,f,e)
    null=[]
    for i in range(N_NULL):
        r=fold(scramble(x,rng))
        null.append(dict(dim=r[:,0,0].max(),bright=r[:,1,0].max()))
    return {**key,'status':'ok','crowd':crowd,'minutes':duration,'P':P,'single':single,
            'periodic':inj,'null':null}


def collect(data):
    rows={name:[] for name in ['single','periodic','null']}
    for obs in data.itertuples():
        path=D/(obs.product+'.json')
        if not path.exists(): continue
        m=json.loads(path.read_text())
        if m['status']!='ok': continue
        for bucket in rows:
            for d in m[bucket]:
                rows[bucket].append(dict(tic=obs.tic,sector=obs.sector,Tmag=obs.Tmag,crowd=m['crowd'],
                                         **({'minutes':m['minutes'],'P':m['P']} if bucket=='periodic' else {}),**d))
    for name,lst in rows.items():
        d=pd.DataFrame(lst)
        d.to_csv(O/f'check_{name}.csv',index=False)
        print(name,len(d))
        if not len(d):continue
        if name=='periodic':
            print(d.groupby(['minutes','depth']).recovered.mean().unstack().round(3))
        if name=='single':
            print(d.groupby(['minutes','depth']).apply(lambda g:g.recovered.sum()/g.tested.sum()).unstack().round(3))
        if name=='null':
            print(d[['dim','bright']].quantile([.5,.99,1]).round(3))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--watch',action='store_true')
    ap.add_argument('--summarize',action='store_true')
    args=ap.parse_args()
    data=sample()
    if not args.summarize:
        t=time.time()
        for i,name in enumerate(data['product']):
            path=C/'lc'/name
            out=D/(name+'.json')
            if out.exists(): continue
            while args.watch and not path.exists(): time.sleep(8)
            if path.exists():
                dump(validate(path),out)
                if (i+1)%50==0 or i<2:print(i+1,round(time.time()-t,2),flush=True)
    collect(data)
