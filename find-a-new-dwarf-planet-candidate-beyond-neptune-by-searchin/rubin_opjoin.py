"""Infer and test a second apparition from a frozen catalog arc and later Rubin sightings."""
from rubin_no190 import *
from rubin_stream import stream
from sky import basis
from ztf_extra import cols


def load(i,k,name,live):
    prefix=f'op-{i}-{k}-'
    if live:
        prev=archive(name)
        assert (prev['code']==b'X05').all()
        p=pd.DataFrame({x:prev[x] for x in ('mjd','ra','dec')}).rename(columns={'mjd':'utc'})
        d=pd.read_csv(stream/f'{i:03d}'/'op-observed.csv')
        d=d[d.case==k].copy()
        p=p[p.utc<d.utc.min()-160.]
        p.to_csv(saved/(prefix+'earlier.csv'),index=False)
        d.to_csv(saved/(prefix+'observations.csv'),index=False)
        cat=Catalog()
        j=np.flatnonzero(cat.name==name).item()
        s=state(cat,j)
        seed=pd.DataFrame([dict(name=name,epoch=cat.t[j],**dict(zip(cols,s)))])
        seed.to_csv(saved/(prefix+'seed.csv'),index=False)
    old=pd.read_csv(saved/(prefix+'earlier.csv'))
    d=pd.read_csv(saved/(prefix+'observations.csv'))
    b=pd.read_csv(saved/(prefix+'seed.csv')).iloc[0]
    return old,d,b


def join(i,k,name,live):
    old,d,b=load(i,k,name,live)
    p=to_obs(old)
    x=d.sort_values('utc').drop_duplicates('visit')
    assert len(old)>=5 and len(x)==len(d) and old.utc.max()<x.utc.min()-160
    g=solve(p,b[cols].to_numpy(dtype=float),b.epoch)
    print(b['name'],'prior',len(p),np.ptp(p['mjd']),'RMS',g.rms)
    pred=offset(g,x)
    print('nominal',pred[['utc','err','sigma','V']].round(4).to_string(index=False),flush=True)
    first=x.utc.astype(int).min()
    t=x.utc.astype(int)
    f=solve(np.r_[p,to_obs(x[t==first])],g.state,b.epoch)
    q=offset(f,x[t!=first])
    print('after first night',len(q),'dates',q.utc.astype(int).nunique(),'RMS',np.sqrt(np.mean(q.err**2)),'max',q.err.max(),flush=True)
    allobs=np.r_[p,to_obs(x)]
    u=solve(allobs,f.state,b.epoch)
    print('joint',len(allobs),'RMS',u.rms,'max',norm(u.res).max(),'span',np.ptp(allobs['mjd']),flush=True)
    print('elements',{k:round(float(v),4) for k,v in elements(u.state).items()},flush=True)
    errors=[]
    for night,z in x.groupby(t):
        v=solve(np.r_[p,to_obs(x[t!=night])],u.state,b.epoch)
        y=offset(v,z)
        errors.extend(y.err)
    print('omit each new night RMS',np.sqrt(np.mean(np.square(errors))),'max',max(errors),flush=True)
    # The campaigns are separated by more than 100 days in the later season.
    pred=offset(solve(np.r_[p,to_obs(x[t<61300])],u.state,b.epoch),x[t>=61300])
    print('late visits predicted',pred[['utc','err','sigma']].round(4).to_string(index=False))
    return u


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int,nargs='?',default=27)
    p.add_argument('case',type=int,nargs='?',default=0)
    p.add_argument('name',nargs='?',default='2025 NY190')
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    join(a.tile,a.case,a.name,a.live)
