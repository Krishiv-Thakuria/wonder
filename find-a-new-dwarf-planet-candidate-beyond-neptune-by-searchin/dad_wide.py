"""Break down the inclusive DAD survey by prior identification and extra observations."""
import time,argparse
import numpy as np,pandas as pd
from dad_tracks import base
from survey_api import ROOT
from sky import vec,AS,norm
from scipy.spatial import cKDTree
folder=base/'links140'


def classify(s,indices):
    u=pd.read_csv(base/'screen.csv',keep_default_na=True).set_index('key')
    label=s.key.map(u.nearest)
    close=s.key.map(u['median']).fillna(999).to_numpy()<5
    listed=s.key.map(u.mpcid).notna().to_numpy()
    itf=s.key.map(u.itf).fillna(0).to_numpy()>0
    dad=s.key.notna().to_numpy()
    assert np.all(dad[indices].any(axis=1))
    def flags(mask):return mask[indices].any(axis=1)
    z=pd.DataFrame(dict(listed=flags(listed),near=flags(close),archive=flags(itf)))
    # Some triples contain more than one DAD group.
    first=indices[np.arange(len(z)),dad[indices].argmax(axis=1)]
    z['first']=first
    z['dad']=s.name.values[first]
    z['known']=label.values[first]
    z['ndad']=dad[indices].sum(axis=1)
    return z


def load():
    s=pd.read_csv(folder/'sample.csv.gz',low_memory=False,dtype={'name':str,'code':str})
    a=pd.read_csv(folder/'links.csv.gz')
    index=a[['i','j','k']].to_numpy()
    v=classify(s,index)
    print('fast',len(a),'DAD groups',v['first'].nunique(),'neither',sum(~(v.near|v.listed)),flush=True)
    print(v.groupby(['near','listed','archive']).size().to_string(),flush=True)
    return s,a,index,v


def stats(z):
    print('after correction',len(z),'groups',z['first'].nunique(),flush=True)
    print(z.groupby(['near','listed','archive']).agg(count=('seed','size'),groups=('first','nunique'),best=('rms','min')).round(4).to_string())
    h=z[~(z.near|z.listed)].copy()
    print('unassigned DAD groups',h.dad.nunique(),'orbits',len(h),'H<5',sum(h.H<5),'RMS<0.2',sum(h.rms<.2))
    print(h.sort_values('rms').drop_duplicates('dad').head(15)[['seed','dad','rms','n','H','r','q','inc']].round(3).to_string(index=False),flush=True)
    return h


def wait(p,end):
    while not p.exists() and time.monotonic()<end:
        if (ROOT/'halt').exists() or (base/'stop').exists():return False
        time.sleep(30)
    if not p.exists():return False
    for _ in range(10):
        size=p.stat().st_size
        time.sleep(3)
        if p.stat().st_size==size:return True
    return False


def run(minutes):
    s,a,index,v=load()
    end=time.monotonic()+minutes*60
    if not wait(folder/'accepted.csv.gz',end):return
    b=pd.read_csv(folder/'accepted.csv.gz')
    z=b.join(v,on='seed')
    h=stats(z)
    h.to_csv(folder/'unassigned.csv.gz',index=False)
    if not wait(folder/'details.csv',end):return
    d=pd.read_csv(folder/'details.csv',dtype={'name':str,'code':str})
    d=d.rename(columns={'seed':'fit'})
    # extra.csv uses the compressed accepted-orbit index.
    d=d.join(z[['seed','near','listed','archive','dad','n','H','rms','r','q','inc']],on='fit')
    print('extra',len(d),'orbits',d.fit.nunique(),'positions',d.row.nunique(),'DAD groups',d.dad.nunique(),flush=True)
    f=d[~(d.near|d.listed)]
    f.to_csv(folder/'extra-unknown.csv.gz',index=False)
    for cut in [8.,2.,1.,.5]:
        x=f[f.sep<cut]
        print('under',cut,'instances',len(x),'orbits',x.fit.nunique(),'positions',x.row.nunique(),'DAD groups',x.dad.nunique(),flush=True)
    print(f.sort_values('sep').drop_duplicates('dad').head(18)[['fit','dad','name','code','mjd','mag','sep','rms','H','r','inc']].round(4).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
