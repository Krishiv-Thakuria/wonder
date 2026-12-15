"""Identify a bright object contributing a whole season to false PTF orbits."""
from ptf_repeat import *
import tempfile,shutil
import ptf_repeat,ptf_link
from proximity import state
from sky import norm,vec,AS
from pathlib import Path
saved=Path('measurements')

def save():
    w=sky/'000'
    a=pd.read_csv(sky/'000.csv.gz')
    a.to_csv(saved/'palomar-000.csv.gz',index=False)
    for key in ('used','confirmed'):
        shutil.copyfile(w/(key+'.csv'),saved/f'palomar-{key}.csv')
    cat=Catalog()
    j=np.flatnonzero(np.char.find(cat.name,'Eris')>=0).item()
    pd.DataFrame([dict(name=cat.name[j],epoch=cat.t[j],**dict(zip(cols,state(cat,j))))]).to_csv(saved/'palomar-known.csv',index=False)

def solve(z,row):
    h=Fit(z.mjd,site,z.ra,z.dec,.26,epoch=row.epoch,limits=(55000.,56300.))
    h.solve(row[cols].values.astype(float))
    return h

def residual(g,z):
    p,c,_=g.predict(z.mjd.values,site)
    err=AS*norm(vec(*p.T)-vec(z.ra,z.dec))
    return err,np.sqrt(np.linalg.eigvalsh(c)[:,1])

def check():
    f=pd.read_csv(saved/'palomar-confirmed.csv')
    b=pd.read_csv(saved/'palomar-used.csv')
    obs=pd.read_csv(saved/'palomar-000.csv.gz')
    k=pd.read_csv(saved/'palomar-known.csv').iloc[0]
    a=b[b.case==0]
    assert len(a)==a.sid.nunique() and a.mjd.astype(int).nunique()==17
    # Propagate the same stored catalog orbit to every field timestamp.
    t,ix=np.unique(obs.mjd,return_inverse=True)
    h=Fit(t,site,np.repeat(25.,len(t)),np.repeat(-4.,len(t)),.26,epoch=k.epoch)
    truth=h.evaluate(k[cols].to_numpy(float),h.t,h.obs)[0][ix]
    miss=AS*norm(truth-vec(obs.ra,obs.dec))
    eris=set(obs.sid[miss<1.15])
    print('all point source matches',len(eris),'maximum',miss[miss<1.15].max(),'total',len(obs))
    print('extra outside largest',len(eris-set(a.sid)))
    assert set(a.sid)<=eris
    for j,row in f.iterrows():
        z=b[b.case==row.case].copy()
        g=solve(z,row)
        assert abs(g.rms-row.rms)<.001
        print('case',j,len(z),'nights',z.mjd.astype(int).nunique(),'RMS',g.rms,'r',row.r,'matches Eris',sum(z.sid.isin(eris)),flush=True)
        yr=seasons(z.mjd,25.35)
        for t in sorted(np.unique(yr)):
            x=z[yr==t]
            keep=z[yr!=t]
            if len(keep)<4 or np.ptp(keep.mjd)<150:
                print('omit',t,'insufficient independent baseline')
                continue
            y=solve(keep,row)
            err,sig=residual(y,x)
            print('omit',t,len(x),'min',round(err.min(),4),'max',round(err.max(),4),'sigma',round(sig.max(),4))
        if j>0:
            assert set(z.sid[~z.seed])<=eris
            e,sig=residual(g,a[~a.sid.isin(z.sid)])
            print('unused Eris visits',len(e),'within one arcsec',sum(e<1),'largest',e.max())
    return eris

def repeat(eris):
    prev=ptf_repeat.sky,ptf_link.sky
    with tempfile.TemporaryDirectory() as tmp:
        try:
            loc=Path(tmp)
            ptf_link.sky=ptf_repeat.sky=loc
            shutil.copyfile(saved/'palomar-000.csv.gz',loc/'000.csv.gz')
            screen(0,build(loc))
            info=test(0,make_predictor(loc),Catalog())
            w,m,a,d=data(0)
            q=pd.read_csv(w/'fifth.csv.gz')
            use=d.index.isin(q.trial)
            n=np.isin(a.sid.to_numpy()[d[keys].values],list(eris)).sum(axis=1)
            print('seed member counts',pd.crosstab(n,use))
            print('fifth exposures',len(q),'from Eris',int(np.isin(a.sid.to_numpy()[q.member],list(eris)).sum()))
            assert set(a.sid.to_numpy()[q.member])<=eris
            assert sorted(pd.read_csv(w/'used.csv').sid)==sorted(pd.read_csv(saved/'palomar-used.csv').sid)
            print(info,flush=True)
        finally:
            ptf_repeat.sky,ptf_link.sky=prev

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--search',action='store_true')
    a=p.parse_args()
    if a.freeze:save()
    ids=check()
    if a.search:repeat(ids)
