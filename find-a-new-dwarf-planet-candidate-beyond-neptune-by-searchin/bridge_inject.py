"""Isolated, conditional geometric completeness on a real plane-field cadence."""
from pathlib import Path
import itertools,argparse
import numpy as np,pandas as pd
from middle_pair import build,base
from sky import AS,basis,vec,tdb,observer,C,SYSTEM,norm,drift

sample=Path('measurements/plane-times.csv')


def timing(freeze=False):
    if freeze:
        a=pd.read_csv(base/'bridge'/'001-sources.csv.gz')
        a.groupby(a.mjd.astype(int)).mjd.min().reset_index(drop=True).to_csv(sample,index=False)
    t=pd.read_csv(sample).mjd.to_numpy()
    years=np.floor((t-51544)/365.25)
    options=[]
    for a,b in itertools.combinations(range(len(t)),2):
        if not 1.46<t[b]-t[a]<119.99 or years[a]!=years[b]:continue
        for i in np.flatnonzero((years<years[a])&(t[a]-t>180.01)&(t[a]-t<1249.99)):
            for l in np.flatnonzero((years>years[b])&(t-t[b]>180.01)&(t-t[b]<1249.99)&(t-t[i]<1949.99)):
                options.append([t[i],t[a],t[b],t[l]])
    return np.asarray(options)


def run(n,freeze=False):
    fn=build(base/'injection')
    rng=np.random.default_rng(231723)
    possible=timing(freeze)
    times=possible[rng.integers(len(possible),size=n)]
    print('distinct cadences',len(possible),'trials per noise level',n)
    center=(269.,-28.5)
    local=basis(vec(*center))
    t,ix=np.unique(times.ravel(),return_inverse=True)
    o=(observer(t,'W84')@local.T)[ix].reshape(n,4,3)
    tdbt=tdb(times)
    epoch=(tdbt[:,1]+tdbt[:,2])/2
    bins=np.arange(n)%4
    edges=np.array([55,80,120,200,350])
    r=np.exp(rng.uniform(np.log(edges[bins]),np.log(edges[bins+1])))
    v=np.sqrt(SYSTEM/r)
    angle=rng.uniform(-np.pi,np.pi,n)
    vt=rng.uniform(.55,1.15,n)*v
    vr=rng.uniform(-.5,.5,n)*v
    pos=np.column_stack([.5*(o[:,1,:2]+o[:,2,:2]),r])
    state=np.column_stack([pos,vt*np.cos(angle),vt*np.sin(angle),vr])
    light=tdbt-r[:,None]/C
    for _ in range(4):
        delta=drift(state[:,None],light-epoch[:,None])-o
        light=tdbt-norm(delta)/C
    sky=AS*delta[:,:,:2]/delta[:,:,2:]
    errors=rng.normal(size=sky.shape)
    records=np.empty((n,4,7))
    records[:,:,0]=tdbt+o[:,:,2]/C
    records[:,:,3:6]=o
    records[:,:,3:5]*=AS
    records[:,:,6]=21+rng.normal(0,.17,(n,4))
    infield=norm(sky).max(axis=1)<.74*3600
    results=[]
    for sigma in [0.,.12,.25]:
        records[:,:,1:3]=sky+sigma*errors
        counters=np.zeros((n,8),dtype='i8')
        for x,count in zip(records,counters):
            code=fn(x.ctypes.data,4,b'/dev/null',count.ctypes.data,1950.)
            if code:raise RuntimeError(code)
        q=pd.DataFrame(dict(sigma=sigma,near=edges[bins],r=r,infield=infield,success=counters[:,-1]>0))
        results.append(q)
    data=pd.concat(results,ignore_index=True)
    data.to_csv(base/'injection'/'recovery.csv.gz',index=False)
    print('all trials')
    print(data.groupby('sigma').success.agg(['size','sum','mean']).round(4).to_string())
    a=data[data.infield]
    print('inside the field')
    print(a.groupby(['sigma','near']).success.agg(['size','sum','mean']).round(4).to_string())
    print(a.groupby('sigma').success.agg(['size','sum','mean']).round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--count',type=int,default=20000)
    a=p.parse_args()
    run(a.count,a.freeze)
