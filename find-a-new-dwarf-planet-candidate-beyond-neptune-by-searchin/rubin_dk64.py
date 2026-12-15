"""Validate January 2026 alerts using only the February arc and one January date."""
from fink_known import solve,archive,Catalog,state,AS,norm,vec,elements
from sky import dtype
from pathlib import Path
import numpy as np,pandas as pd,argparse
saved=Path('measurements')
from rubin_stream import raw


def to_obs(d):
    a=np.zeros(len(d),dtype=dtype)
    a['mjd']=d.utc
    a['code']=b'X05'
    for c in ('ra','dec'):a[c]=d[c]
    return a


def at(g,d):
    utc,ix=np.unique(d.utc.values,return_inverse=True)
    p,c,r=g.predict(utc,'X05')
    resid=AS*norm(vec(*p[ix].T)-vec(d.ra,d.dec))
    return d.assign(dist=resid,sigma=np.sqrt(np.linalg.eigvalsh(c)[ix,1]))


def check(live):
    name='2026 DK64'
    t=pd.read_csv(saved/'cosmos-paths.csv').query('tile==16 and case==16').iloc[0]
    d=pd.read_csv(saved/'cosmos-obs.csv').set_index('measurement_id',drop=False).loc[list(map(int,t.ids.split()))]
    cold=saved/'dk64-archive.csv'
    if live:
        a=archive(name)
        a=a[(a['mjd']>=61090)&(a['mjd']<61098)]
        pd.DataFrame({k:a[k] for k in ('mjd','ra','dec')}).to_csv(cold,index=False)
    a=to_obs(pd.read_csv(cold).rename(columns={'mjd':'utc'}))
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    fit=solve(a,state(cat,j),cat.t[j])
    prior=at(fit,d)
    print('February',len(a),np.ptp(a['mjd']),'RMS',fit.rms,'prior errors',prior.dist.values.round(3),'sigma',prior.sigma.values.round(3))
    # Assimilate only the earliest night, then seek detections on all dates.
    start=d[d.utc.astype(int)==61058]
    g=solve(np.r_[a,to_obs(start)],fit.state,fit.epoch)
    if live:
        z=pd.concat([raw(i) for i in range(14,23)],ignore_index=True).drop_duplicates('measurement_id')
        z=z[(z.utc<61089)&(~z.isnegative)&(~z.isdipole)&z.ra.notna()&z.dec.notna()]
        print('search pool',len(z),z.visit.nunique(),z.utc.astype(int).nunique(),flush=True)
        x=at(g,z)
        x=x[x.dist<3.].sort_values('utc')
        x.to_csv(saved/'dk64-near.csv',index=False)
    x=pd.read_csv(saved/'dk64-near.csv')
    y=at(g,x)
    np.testing.assert_allclose(x.dist,y.dist,rtol=.002,atol=.001)
    use=y[y.dist<.7].sort_values('dist').drop_duplicates('visit').sort_values('utc')
    other=use[use.utc.astype(int)!=61058]
    print('independent',len(other),'days',other.utc.astype(int).nunique(),'RMS',np.sqrt(np.mean(other.dist**2)),'max',other.dist.max(),flush=True)
    print(use.groupby(use.utc.astype(int)).agg({'measurement_id':'size','dist':'max','V':'median'}).round(4),flush=True)
    print('new relative to seed',len(use[~use.measurement_id.isin(d.measurement_id)]))
    assert set(start.measurement_id)<=set(use.measurement_id)
    s=np.r_[a,to_obs(use)]
    u=solve(s,g.state,g.epoch)
    print('joint',len(s),'span',np.ptp(s['mjd']),'RMS',u.rms,'max',norm(u.res).max(),'r',elements(u.state)['r'])
    errs=[]
    for day,q in use.groupby(use.utc.astype(int)):
        small=use[use.utc.astype(int)!=day]
        m=solve(np.r_[a,to_obs(small)],fit.state,fit.epoch)
        errs.extend(at(m,q).dist.values)
    print('omit whole January dates',len(errs),'RMS',np.sqrt(np.mean(np.square(errs))),'max',max(errs))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    check(p.parse_args().live)
