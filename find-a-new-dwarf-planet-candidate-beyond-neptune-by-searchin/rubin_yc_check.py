"""Separate 2025 YC23 alerts by exact visit time and published DIA identifier."""
from rubin_yc import *

def check(freeze=False):
    a,b,f,g=tests()
    x=a[a['code']==b'X05']
    gap=abs(b.utc.values[:,None]-x['mjd'][None,:])*86400.
    j=gap.argmin(axis=1)
    d=at(g,b)
    d['dt']=gap.min(axis=1)
    d['mpc']=d.dt<3.
    d['sep']=AS*norm(vec(d.ra,d.dec)-vec(x['ra'][j],x['dec'][j]))
    ext=sources()[1].query('designation=="2025 YC23"')
    d['cerati']=d.measurement_id.isin(ext.diaSourceId)
    close=np.min(abs(d.utc.values[:,None]-ext.mjd_utc.values)*86400.,axis=1)<.2
    assert np.all(close==d.cerati)
    d['other']=~(d.mpc|d.cerati)
    assert d.loc[~d.mpc,'dt'].min()>30 and d.loc[d.mpc,'sep'].max()<.7
    assert np.unique(j[d.mpc.values]).size==sum(d.mpc)
    print('MPC',sum(d.mpc),'max',d[d.mpc].sep.max(),'other work',sum(d.cerati),'overlap',sum(d.cerati&d.mpc))
    y=d[d.other].copy()
    print('other',len(y),'dates',y.utc.astype(int).nunique(),'max',y.dist.max(),'rms',np.mean(y.dist**2)**.5)
    print('max among all',d.dist.max(),flush=True)
    v=d[~d.mpc]
    full=np.r_[a,to_obs(v)]
    h=solve(full,g.state,g.epoch)
    print('joint',len(full),'rms',h.rms,'max',norm(h.res).max(),'span',np.ptp(full['mjd']),'r',elements(h.state)['r'])
    # Refit an independent solution using alternate nights of only this
    # blind set, and evaluate on all remaining observing dates.
    dates=d.utc.astype(int)
    for k in (0,1):
        train=dates.isin(sorted(dates.unique())[k::2])
        q=solve(to_obs(d[train]),f.state,f.epoch)
        z=at(q,d[~train])
        print('split',k,'predictions',len(z),'max',max(z.dist),'rms',np.mean(z.dist**2)**.5,flush=True)
    path=saved/'yc23-comparison.csv'
    if freeze:
        d[['measurement_id','visit','utc','V','dt','mpc','sep','cerati','other','dist']].to_csv(path,index=False)
        pd.DataFrame([dict(epoch=h.epoch,**dict(zip(cols,h.state)))]).to_csv(saved/'yc23-state.csv',index=False)
        pd.DataFrame(h.cov,columns=cols).to_csv(saved/'yc23-cov.csv',index=False)
    else:
        z=pd.read_csv(path)
        assert np.array_equal(z.measurement_id,d.measurement_id) and np.array_equal(z.other,d.other)
        np.testing.assert_allclose(d.dist,z.dist,atol=.0001)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    check(p.parse_args().freeze)
