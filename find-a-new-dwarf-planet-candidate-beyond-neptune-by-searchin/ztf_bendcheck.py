"""Replay curvature selection, per-alert refits and gravitational fifth-night tests."""
from ztf_bendtest import *
from pathlib import Path
import shutil,tempfile
from orbit import Gravity
saved=Path('measurements')/'bends'
def freeze():
    saved.mkdir(exist_ok=True)
    for name in ['groups.csv.gz','fields.csv','tests.csv','triples.csv.gz','tags.csv','labeled.csv','fit.csv','alerts.csv','full.csv','spread.csv','possible.csv','more.csv','result.csv']:
        shutil.copyfile(home/name,saved/name)
def exact(d,z):
    d=d.sort_values('mjd').copy()
    t=tdb(d.mjd.values)
    sky=vec(d.ra,d.dec)
    obs=observer(d.mjd.values,'I41')
    g=Gravity(t.min()-6,t.max()+2)
    b=pd.read_csv(saved/'alerts.csv')
    m=pd.read_csv(saved/'more.csv')
    a=pd.read_csv(saved/'full.csv').set_index('trial')
    rows=[]
    for j,r in z.iterrows():
        w=pd.concat([b[b.oid.isin(a.loc[r.trial].ids.split())],m[m.oid==r.id]])
        at=g.integrate(r[cols].to_numpy(float),r.epoch,t.min()-6,t.max()+1)
        te=t
        for _ in range(3):
            v=at(te)[:,:3]-obs
            te=t-norm(v)/C
        gap=np.min(abs(d.mjd.to_numpy()[:,None]-w.mjd.to_numpy()),axis=1)
        sep=AS*norm(unit(v)-sky)
        sep[gap<.63]=np.inf
        i=sep.argmin()
        rows.append(dict(trial=r.trial,id=r.id,extra=d.id.iat[i],miss=sep[i]))
    x=pd.DataFrame(rows)
    print('fifth-night exact',len(x),'minimum',x.nsmallest(4,'miss').round(4).to_string(index=False),flush=True)
    return x
def check(full):
    d=pd.read_csv(saved/'groups.csv.gz',low_memory=False)
    h=pd.read_csv(saved/'triples.csv.gz')
    tests=pd.read_csv(saved/'tests.csv')
    if full:
        with tempfile.TemporaryDirectory() as tmp:
            w=Path(tmp)
            scan(build(),d,pd.read_csv(saved/'fields.csv'),162.,w)
            replay=pd.read_csv(w/'triples.csv.gz')
            assert set(map(tuple,h[['i','j','k']].values))==set(map(tuple,replay[['i','j','k']].values))
    x=pd.read_csv(saved/'tags.csv')
    a=classify(h,x)
    assert len(h)==tests.kept.sum()
    print('fields, groups, triples',len(tests),len(d),len(h))
    q=a[(a.near=='')&(a.pluto==0)&(a.knownpos<2)]
    b=pd.read_csv(saved/'alerts.csv')
    v=pd.read_csv(saved/'fit.csv')
    f=pd.read_csv(saved/'full.csv')
    print('screened, possible, below .55',len(q),len(v),sum(v.rms<.55),'individual alerts',b.candid.nunique())
    if full:
        from ztf_bendfit import fit as fit_triples
        y=fit_triples(q,d)
        assert set(y.trial)==set(v.trial)
        w=fitall(v[v.rms<.55],h,b,d)
        assert set(w.trial)==set(f.trial)
        np.testing.assert_allclose(w.rms,f.rms,atol=.0001)
        with tempfile.TemporaryDirectory() as tmp:
            search_all(saved,Path(tmp))
            u=pd.read_csv(Path(tmp)/'possible.csv')
            p=pd.read_csv(saved/'possible.csv')
            assert set(zip(u.trial,u.id))==set(zip(p.trial,p.id))
            np.testing.assert_allclose(u.rms,p.rms,atol=.0001)
    s=pd.read_csv(saved/'spread.csv')
    print('families',sum((s.grid<.56)&(s.states>0)),'close',s.close.sum(),'extended',s.fit.sum())
    z=test(saved,False)
    np.testing.assert_allclose(z.rms,pd.read_csv(saved/'result.csv').rms,atol=.0001)
    exact(d,z)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    check(a.all)
