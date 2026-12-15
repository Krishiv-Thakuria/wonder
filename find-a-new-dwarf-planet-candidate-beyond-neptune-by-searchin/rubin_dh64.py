"""Compare the independently linked DH64 arc with published X05 observations."""
from rubin_verify import *
from rubin_dk64 import archive,at,saved
from rubin_prior import sources
from astropy.time import Time

w=area/'optimized1'
name='2026 DH64'

def freeze():
    a=archive(name)
    assert (a['code']==b'X05').all()
    pd.DataFrame({k:a[k] for k in ('mjd','ra','dec')}).to_csv(saved/'dh64-archive.csv',index=False)
    x=data()
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    from proximity import state
    start=state(cat,j)
    epoch=cat.t[j]
    pd.DataFrame([dict(name=name,epoch=epoch,**dict(zip(cols,start)))]).to_csv(saved/'dh64-initial.csv',index=False)
    b,c=candidate(w,68,4)
    b=x[x.measurement_id.isin(b.measurement_id)]
    b.to_csv(saved/'dh64-blind.csv',index=False)
    f=solve(to_obs(b),c[cols].to_numpy(float),c.epoch)
    near=at(f,x)
    near[near.dist<4.].to_csv(saved/'dh64-all.csv',index=False)
    print('all alerts',len(x),'blind matches',len(b),'near',sum(near.dist<4.))
    c.to_frame().T.to_csv(saved/'dh64-blind-state.csv',index=False)

def check():
    cat=pd.read_csv(saved/'dh64-initial.csv').iloc[0]
    b=pd.read_csv(saved/'dh64-blind.csv')
    s=pd.read_csv(saved/'dh64-blind-state.csv').iloc[0]
    f=solve(to_obs(b),s[cols].to_numpy(float),s.epoch)
    print('blind fit',len(b),b.utc.astype(int).nunique(),f.rms,elements(f.state),flush=True)
    old=pd.read_csv(saved/'dh64-archive.csv').rename(columns={'mjd':'utc'})
    a=to_obs(old)
    direct=at(f,old)
    print('predictions at MPC dates',np.max(direct.dist),np.mean(direct.dist**2)**.5,flush=True)
    g=solve(a,cat[cols].to_numpy(float),cat.epoch)
    x=pd.read_csv(saved/'dh64-all.csv')
    y=at(f,x)
    print('nearby',len(y),'MPC span',np.ptp(a['mjd']),'MPC rms',g.rms,flush=True)
    d=y[y.dist<.67].sort_values('dist').drop_duplicates('visit').sort_values('utc').copy()
    gap=abs(d.utc.to_numpy()[:,None]-a['mjd'][None,:])*86400.
    index=np.argmin(gap,axis=1)
    d['dt']=gap.min(axis=1)
    d['sep']=AS*norm(vec(d.ra,d.dec)-vec(a['ra'][index],a['dec'][index]))
    d['mpc']=d.dt<3.
    ext=sources()[1].query('designation=="2026 DH64"')
    d['cerati']=d.measurement_id.isin(ext.diaSourceId)
    close=np.min(abs(d.utc.values[:,None]-ext.mjd_utc.values)*86400.,axis=1)<.2
    assert np.all(close==d.cerati) and d.loc[~d.mpc,'dt'].min()>30
    d['outside']=~(d.mpc|d.cerati)
    d['prior']=at(g,d).dist
    print('confirmed',len(d),'mpc time matches',sum(d.mpc),'max sep',d[d.mpc].sep.max(),'Cerati',sum(d.cerati),'outside',sum(d.outside),flush=True)
    assert d[d.mpc].sep.max()<.7
    print(d.groupby(d.utc.astype(int)).agg(n=('visit','size'),mpc=('mpc','sum'),cerati=('cerati','sum'),other=('outside','sum'),prior=('prior','max')).round(3).to_string())
    # Anchor using one published early date and forecast every other night.
    add=d[~d.mpc].copy()
    t0=add.utc.astype(int).min()
    z=add[add.utc.astype(int)==t0]
    m=solve(np.r_[a,to_obs(z)],g.state,g.epoch)
    other=add[add.utc.astype(int)!=t0]
    h=at(m,other)
    print('anchor',t0,len(z),'other',len(h),'dates',h.utc.astype(int).nunique(),'worst',h.dist.max(),'RMS',np.mean(h.dist**2)**.5)
    if d.outside.any():
        u=solve(np.r_[a,to_obs(add[add.cerati])],g.state,g.epoch)
        latest=at(u,d[d.outside])
        print('absent from both',len(latest),'dates',latest.utc.astype(int).nunique(),'max',latest.dist.max(),'rms',np.mean(latest.dist**2)**.5)
    full=np.r_[a,to_obs(add)]
    joint=solve(full,g.state,g.epoch)
    print('combined',len(full),'arc',np.ptp(full['mjd']),'rms',joint.rms,'max',norm(joint.res).max(),'orbit',elements(joint.state))
    print('start',Time(full['mjd'].min(),format='mjd').isot,'end',Time(full['mjd'].max(),format='mjd').isot)
    return d,joint

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    d,g=check()
    if a.freeze:
        d.to_csv(saved/'dh64-compared.csv',index=False)
        pd.DataFrame([dict(epoch=g.epoch,**dict(zip(cols,g.state)))]).to_csv(saved/'dh64-joint.csv',index=False)
    else:
        expected=pd.read_csv(saved/'dh64-compared.csv')
        assert np.allclose(expected.prior,d.prior,atol=.001)
