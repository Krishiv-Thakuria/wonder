"""Count unique alert sequences and refit the four-year ZTF tracks."""
from ztf_appulse import *
from pan_search import model as solve
from known import Catalog
from sky import observer,tdb
from proximity import state
def freeze():
    s,a,d,t=live(108)
    s=s[s.allrows<=3800].copy()
    a=a[a.tile.isin(s.tile)].reset_index(drop=True)
    d=d[d.tile.isin(s.tile)].copy()
    t=t[t.oid.isin(d.id)].copy()
    t=t.drop_duplicates(['oid','candid'])
    m=(home/'r40'/'000')
    o=pd.read_csv(m/'orbits.csv').drop(columns=['H','dV'])
    p=pd.read_csv(m/'positions.csv').drop(columns='V')
    a=a.drop(columns=[x for x in ('V','H') if x in a])
    d=d.drop(columns='V')
    cat=Catalog()
    j=np.flatnonzero(np.char.endswith(cat.name,' Eris')).item()
    e=pd.DataFrame([dict(epoch=cat.t[j],**dict(zip(cols,state(cat,j))))])
    for k,x in dict(counts=s,arcs=a,means=d,alerts=t,control=o,members=p,state=e).items():
        x.to_csv(saved/f'ztf-years-{k}.csv',index=False)
def run(full):
    def load(k):return pd.read_csv(saved/f'ztf-years-{k}.csv')
    s,a,d,t=[load(j) for j in ('counts','arcs','means','alerts')]
    assert not s.tile.duplicated().any() and s.fitted.sum()==len(a)
    assert not t.duplicated(['oid','candid']).any()
    assert set(t.oid)==set(d.id)
    dup=t[t.candid.duplicated(keep=False)]
    assert (dup.groupby('candid')[['mjd','ra','dec']].nunique()==1).all().all()
    r=load('control').iloc[0]
    p=load('members').sort_values('mjd')
    e=load('state').iloc[0]
    assert set(p.id)==set(r.ids.split())
    z=a[a.ids.map(lambda ids:set(ids.split())<=set(p.id))]
    print('control combinations',len(z),'distinct',z.ids.nunique(),'tiles',z.tile.unique().tolist())
    print('other combinations',len(a)-len(z),'distinct',a[~a.index.isin(z.index)].ids.nunique())
    print('distinct control groups',len(p))
    f=Fit(p.mjd,site,p.ra,p.dec,.15,epoch=e.epoch,limits=(58000.,61600.))
    err=AS*norm(f.evaluate(e[cols].to_numpy(float),f.t,f.obs)[0]-f.v)
    print('Eris predicted errors',np.quantile(err,[.5,.99,1.]))
    g=solve(p,r,(58000.,61600.),site)
    assert abs(g.rms-r.rms)<.0001
    print('Eris positions',len(p),'nights',p.mjd.astype(int).nunique(),'seasons',p.year.nunique(),
          'days',np.ptp(p.mjd),'RMS',g.rms,'r',elements(g.state)['r'],flush=True)
    if full:
        errs=[]
        for day,x in p.groupby(p.mjd.astype(int)):
            u=solve(p[p.mjd.astype(int)!=day],r,(58000.,61600.),site)
            rd=u.predict(x.mjd.to_numpy(),site)[0]
            errs.extend(AS*norm(vec(*rd.T)-vec(x.ra,x.dec)))
        print('Eris worst omitted night',max(errs),flush=True)
        assert abs(max(errs)-r.hold)<.002
    b=report(s,a,d,t)
    assert (b[b.tile!=0].rms>.59).all() and (b[b.tile!=0].reverse>=1).all()
    if full:
        # The control subarcs share most of their observations.
        for _,row in z[z.tile==0].drop_duplicates('ids').iterrows():
            v=d[(d.tile==0)&d.id.isin(row.ids.split())]
            assert v.year.nunique()==4
            h=Fit(v.mjd,site,v.ra,v.dec,.18,epoch=row.epoch).solve(row[cols].to_numpy(float))
            assert h.rms<.42
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    run(a.all)
