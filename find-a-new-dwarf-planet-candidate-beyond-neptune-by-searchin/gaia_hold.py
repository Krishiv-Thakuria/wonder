"""Test long extrapolations on Gaia and ground anchors with no DR3 or strong rate veto."""
from gaia_rate import *
from sky import elements,observer
from ztf_sparse import seasons
from orbit import Fit

def keep(a):
    stars=pd.read_csv(saved/'gaia4-stars.csv')
    rates=pd.read_csv(saved/'gaia4-links-rates.csv')
    return a[~a.gaia.isin(stars[(stars['shift']==0)&(stars.sep<.6)].row)&~a.gaia.isin(rates[rates.z>5].row)]

def check(a,b,d):
    for _,r in keep(a).iterrows():
        if (ROOT/'halt').exists() or (store/'stop').exists():return
        h=b[(b.seed==r.seed)&(b.extra==r.extra)].sort_values('mjd')
        assert len(h)==r.n and (h.code=='Gaia').sum()==1
        t=h.mjd.to_numpy()
        sc=h.code.to_numpy()=='Gaia'
        code=np.where(sc,'500',h.code.to_numpy()).astype('S3')
        o=observer(t,code)
        o[sc]=d.loc[r.gaia,['x_gaia','y_gaia','z_gaia']].to_numpy(float)
        v=vec(h.ra,h.dec)
        years=seasons(t,h.ra.iloc[np.flatnonzero(sc)[0]])
        sig=np.where(sc,.37,.40)
        def solve_set(use,y):
            f=Fit(t[use],code[use],h.ra.to_numpy()[use],h.dec.to_numpy()[use],sig[use],epoch=r.epoch,limits=(t.min()-5,t.max()+5))
            f.obs=o[use]
            return f.solve(y)
        allfit=solve_set(t>0,r[cols].to_numpy(float))
        for y in np.unique(years):
            test=years==y
            rec=dict(seed=r.seed,extra=r.extra,gaia=r.gaia,season=y,space=bool(sc[test].any()),joint=allfit.rms,
                train=int(sum(~test)),ntest=int(sum(test)),status='insufficient')
            if rec['train']>=3:
                try:
                    f=solve_set(~test,allfit.state)
                    p,j,_=f.evaluate(f.state,tdb(t[test]),o[test])
                    jac=AS*np.einsum('nij,njk->nik',basis(p)[:,:2],j)
                    err=AS*norm(v[test]-p)
                    e=elements(f.state)
                    sigma=np.sqrt(np.linalg.eigvalsh(jac@f.cov@jac.swapaxes(1,2))[:,-1])
                    rec.update(status='fit',rms=f.rms,r=e['r'],a=e['a'],q=e['q'],miss=err.max(),sigma=sigma.max())
                except (ValueError,np.linalg.LinAlgError,RuntimeError):rec.update(status='failed')
            print(int(r.seed),int(r.gaia),y,rec['status'],round(rec.get('miss',np.nan),3),flush=True)
            yield rec

def run(freeze):
    a,b,d=load()
    p=saved/'gaia4-holds.csv'
    if freeze:
        q=pd.DataFrame(check(a,b,d))
        if q.seed.nunique()!=keep(a).seed.nunique():raise RuntimeError('pending cases')
        q.to_csv(p,index=False)
    z=pd.read_csv(p)
    print('cases',len(keep(a)),'season tests',len(z),'outcomes',z.status.value_counts().to_dict())
    print(z.groupby(['seed','gaia']).agg({'miss':'max','sigma':'max','train':'min'}).round(2).to_string())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
