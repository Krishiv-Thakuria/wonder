"""Test whether the rejected linkage contains actual later detections of 2025 NO190."""
from fink_known import solve,archive,Catalog,state,AS,norm,vec,elements
from rubin_case import base,saved,pd,np,argparse
from sky import dtype,tdb,basis


def offset(g,d):
    p,c,r=g.predict(d.utc.values,'X05')
    pred=vec(*p.T)
    res=AS*np.einsum('nij,nj->ni',basis(pred)[:,:2],vec(d.ra,d.dec)-pred)
    q=d.copy()
    q['east'],q['north']=res.T
    q['err']=norm(res)
    q['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    return q


def to_obs(d):
    a=np.zeros(len(d),dtype=dtype)
    a['mjd']=d.utc
    a['code']=b'X05'
    for c in ('ra','dec'):a[c]=d[c]
    return a


def test(live):
    cat=Catalog()
    name='2025 NO190'
    j=np.flatnonzero(cat.name==name).item()
    path=saved/'NO190-prior.csv'
    if live:
        old=archive(name)
        old=old[old['mjd']<61000]
        assert np.all(old['code']==b'X05')
        pd.DataFrame({'utc':old['mjd'],'ra':old['ra'],'dec':old['dec']}).to_csv(path,index=False)
    old=to_obs(pd.read_csv(path))
    g=solve(old,state(cat,j),cat.t[j])
    first=171141188334649466
    if live:
        d=pd.read_csv(base/'cross-50-70-90'/'test-0'/'other.csv')
    else:d=pd.read_csv(saved/'NO190-search.csv')
    t=d[d.oid==first]
    assert len(t)==2
    print('archived',len(old),'prior RMS',round(g.rms,4),'new',len(t),flush=True)
    x=offset(g,d)
    print('closest at each date',x.sort_values('err').drop_duplicates(x.columns[x.columns=='utc']).assign(day=lambda y:y.utc.astype(int)).drop_duplicates('day')[['utc','V','err','east','north','sigma']].head(12).round(3).to_string(index=False),flush=True)
    if live:x.sort_values("err").drop_duplicates("visit").to_csv(saved/'NO190-search.csv',index=False)
    t=t.sort_values('utc')
    f=solve(np.r_[old,to_obs(t.head(1))],g.state,g.epoch)
    print('within-night check',offset(f,t.tail(1)).err.values,flush=True)
    fit=solve(np.r_[old,to_obs(t)],g.state,g.epoch)
    print('joint RMS',fit.rms,'max',norm(fit.res).max(),elements(fit.state),flush=True)
    y=offset(fit,d)
    z=y[(y.err<2)|(y.oid==first)].sort_values('utc')
    print(z[['measurement_id','utc','V','err','east','north','sigma']].round(4).head(25).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    test(p.parse_args().live)
