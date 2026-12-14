"""Test four-night geometric recovery on actual dates from the two pilot fields."""
import argparse, itertools
import numpy as np
import pandas as pd
from sky import AS, SYSTEM, C, vec, basis, unit, norm, drift, observer, tdb
from survey_api import ROOT
from survey_download import trial
from survey_match import build


def dates(tile):
    d=pd.read_csv(ROOT/'pairs'/f'{tile:04d}.sources.csv.bz2')
    # One visit per night, the first with a usable catalog singleton.
    t=d.groupby(d.mjd.astype(int)).mjd.min().values
    return np.array([q for q in itertools.combinations(t,4)
                     if 3.<=q[-1]-q[0]<=130. and np.min(np.diff(q))>.56])


def simulate(tile,n,rng,ts=None):
    center=trial[tile][:2]
    local=basis(vec(*center))
    if ts is None:ts=dates(tile)
    t=ts[rng.integers(len(ts),size=n)]
    epochs,ix=np.unique(t.ravel(),return_inverse=True)
    o=observer(epochs,'W84')[ix].reshape(n,4,3)@local.T
    toa=tdb(t)
    mid=(toa[:,0]+toa[:,3])*.5
    bins=np.arange(n)%5
    edges=np.array([30,50,100,200,500,1200])
    dist=np.exp(rng.uniform(np.log(edges[bins]),np.log(edges[bins+1])))
    # At the middle epoch place the source near the line of sight.
    ref=(o[:,0]+o[:,3])*.5
    pos=np.column_stack([ref[:,:2],dist])
    angle=rng.uniform(-np.pi,np.pi,n)
    v=np.sqrt(SYSTEM/dist)*rng.uniform(.45,1.18,n)
    rv=np.sqrt(SYSTEM/dist)*rng.uniform(-.52,.52,n)
    state=np.column_stack([pos,v*np.cos(angle),v*np.sin(angle),rv])
    te=toa-dist[:,None]/C
    for _ in range(4):
        rel=drift(state[:,None],te-mid[:,None])-o
        te=toa-norm(rel)/C
    xy=rel[:,:,:2]/rel[:,:,2:]*AS
    # Position measurements are generated in the same local tangent frame.
    trial_data=np.empty((n,4,7))
    trial_data[:,:,0]=toa+o[:,:,2]/C
    trial_data[:,:,3:6]=o
    trial_data[:,:,3:5]*=AS
    trial_data[:,:,6]=22+rng.normal(0.,.17,(n,4))
    meta=pd.DataFrame(dict(tile=tile,near=edges[bins],far=edges[bins+1],dist=dist,
        days=np.ptp(t,axis=1),radius=norm(xy).max(axis=1)/3600,
        shift=norm(xy[:,3]-xy[:,0])))
    return trial_data,xy,meta


def evaluate(fn,records):
    counters=np.zeros((len(records),5),dtype='i8')
    for j,(p,count) in enumerate(zip(records,counters)):
        result=fn(p.ctypes.data,len(p),b'/dev/null',count.ctypes.data,130.)
        if result:raise RuntimeError('quad failed')
    return counters


def run(n=2500):
    rng=np.random.default_rng(271829)
    fn=build()
    results=[]
    for tile in [0,1]:
        x,sky,meta=simulate(tile,n,rng)
        error=rng.normal(size=sky.shape)
        for sd in (0.,.12,.25):
            x[:,:,1:3]=sky+sd*error
            cnt=evaluate(fn,x)
            q=meta.copy()
            q['sigma']=sd
            q['passed']=cnt[:,-1]
            q['inframe']=q.radius<trial[tile][2]
            results.append(q)
    a=pd.concat(results,ignore_index=True)
    a.to_csv(ROOT/'injected.csv.gz',index=False)
    for label,d in [('geometric only',a),('inside circle',a[a.inframe])]:
        print(label)
        print(d.groupby(['sigma','near']).passed.agg(['size','sum','mean']).round(4).to_string())
        print(d.groupby('sigma').passed.agg(['size','sum','mean']).round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--per-field',type=int,default=2500)
    run(p.parse_args().per_field)
