"""Paired position perturbations for the frozen primary heading predictor."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd

from design import features
from evaluate import KEYS
from inference import results, collapse
from predictors import local, kernel
from tracks import RADIUS, Track, series, windows, clip, displacement, unit

SIGMA=(10,50,100)
DRAWS=16
TARGETS=('shared','split','recorded')


def offset(xy, noise):
    """Transport a tangent-plane displacement along its geodesic in metres."""
    lon,lat=xy.T
    e,n=noise.T
    r=np.hypot(e,n)/RADIUS
    w=np.sinc(r/np.pi)/RADIUS
    x=np.cos(r)*np.cos(lat)-w*n*np.sin(lat)
    y=w*e
    z=np.cos(r)*np.sin(lat)+w*n*np.cos(lat)
    return np.column_stack([lon+np.arctan2(y,x), np.arctan2(z,np.hypot(x,y))])


def forecast(d,models):
    x=local(d)
    x['return_field']=(1-d.crw.values)**2*kernel(d)
    return {name:clip(sum(c*x[k] for k,c in models[name].items())) for name in ('field','local')}


def perturb(tr,base,models,seed):
    rng=np.random.default_rng(seed)
    h,f,i,_=windows(tr)
    f=f[h[:,0]>=len(tr.time)//3]
    assert np.array_equal(base.i.values,f[:,0])
    a,b=f.T
    for draw in range(DRAWS):
        u,v=rng.normal(size=(2,*tr.xy.shape))
        for sigma in SIGMA:
            xy=offset(tr.xy,u*sigma)
            d=features(Track(tr.meta,tr.animal,tr.time,xy))
            if d is None or not np.array_equal(d.i.values,a):
                raise ValueError('Perturbation changed the cohort')
            start=offset(tr.xy[a],v[a]*sigma)
            y=dict(shared=d.y.values,split=unit(displacement(start,xy[b])),recorded=base.y.values)
            p=forecast(d,models)
            losses={label+'_'+m:np.mean(abs(t-z)**2) for label,t in y.items() for m,z in p.items()}
            for label in TARGETS:
                losses[label+'_gain']=losses[label+'_local']-losses[label+'_field']
            losses['excess']=losses['shared_gain']-losses['split_gain']
            yield dict(draw=draw,sigma=sigma,**losses)


def run(split,models):
    reference=pd.read_csv(f'results/{split}_main.csv').query("scenario=='main'").set_index(['study','animal'])
    rows=[]
    draws=[]
    for idx,tr in enumerate(series(split)):
        d=features(tr)
        if d is None:
            continue
        meta={k:d[k].iloc[0] for k in KEYS}
        r=reference.loc[meta['study'],meta['animal']]
        assert len(d)==r.n
        for name,p in forecast(d,models).items():
            assert abs(np.mean(abs(p-d.y.values)**2)-r[name])<1e-8
        noise=pd.DataFrame(perturb(tr,d,models,[911,0 if split=='test' else 1,idx]))
        noise['cluster'],noise['study']=meta['cluster'],meta['study']
        draws.append(noise)
        cols=[k for k in noise if k not in ['study','cluster','draw','sigma']]
        for sigma,g in noise.groupby('sigma'):
            rows.append(dict(**meta,n=len(d),scenario=str(sigma)+'m',**g[cols].mean().to_dict()))
        if len(draws)%20==0:
            print(split,len(draws),'tracks',flush=True)
    assert len(draws)==len(reference)
    out=pd.DataFrame(rows)
    pairs=[(k+'_field',k+'_local') for k in TARGETS]+[('split_gain','shared_gain')]
    stats=results(out,pairs)
    # Paired excess is a difference in gains, not a prediction loss.
    stats.loc[stats.model=='split_gain','relative']=np.nan
    cols=[k+'_gain' for k in TARGETS]+['excess']
    mc=pd.DataFrame([dict(sigma=s,draw=j,**collapse(z,cols).mean().to_dict())
                     for (s,j),z in pd.concat(draws).groupby(['sigma','draw'])])
    for name,data in [('',out),('_stats',stats),('_draws',mc)]:
        data.to_csv(f'results/{split}_noise{name}.csv',index=False,float_format='%.10g')
    print(split,stats[['scenario','model','gain','lo','hi','win']].round(6).to_string(index=False))
    print(mc.groupby('sigma')[cols].std().round(6))


if __name__=='__main__':
    models=json.loads(Path('coefficients.json').read_text())
    for split in sys.argv[1:] or ('test','reserve'):
        run(split,models)
