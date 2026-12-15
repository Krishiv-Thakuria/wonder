"""Test a multi-night 2014 precovery of the published OpenRSI candidate C733."""
from dad_cards import *
from dad_patch import options,grid,execute,exposures
from dad_local import measured
from orbit import Fit
from sky import elements,basis
from pathlib import Path


def search(limit):
    d=sample()
    d=d[d.movid=='FUJ01ca'].copy()
    e=exposures()
    a,b=grid(d)
    w=base/'patch'/'FUJ01ca'
    w.mkdir(parents=True,exist_ok=True)
    z=options(d,a,b,e)
    z.to_csv(w/'options.csv',index=False)
    print(z.round(4).to_string(index=False),flush=True)
    if not len(z):return
    for v in z[(z.radius<300)&(z.gap>2)].sort_values('usable',ascending=False).head(limit).itertuples():
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        if (w/f'day-{v.day}.csv').exists():continue
        try:execute('FUJ01ca',d,a,b,e,v,w)
        except Exception as err:
            print('missing',str(err)[:100],flush=True)
            if getattr(getattr(err,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(15)


def report(freeze):
    a=get('C733').sort_values('mjd_utc').rename(columns={'mjd_utc':'mjd'})
    assert (a.site=='W84').all()
    path=Path('measurements/dad-c733.csv')
    if freeze:measured('FUJ01ca').to_csv(path,index=False)
    d=pd.read_csv(path)
    assert d.mjd.max()<a.mjd.min()
    f=Fit(a.mjd.values,'W84',a.ra.values,a.dec.values,a.sigma_arcsec.values,limits=(d.mjd.min()-3,a.mjd.max()+2))
    f.solve(f.initial(38.))
    pos,c,_=f.predict(d.mjd.values,'W84')
    u=vec(*pos.T)
    v=vec(d.ra,d.dec)
    d['sep']=AS*norm(u-v)
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    d['east'],d['north']=(AS*np.einsum('nij,nj->ni',basis(u)[:,:2],v-u)).T
    print('public',len(a),np.ptp(a.mjd),f.rms,elements(f.state))
    print(d.round(5).to_string(index=False),flush=True)
    use=d[d.sep<1.].copy()
    assert use.mjd.nunique()==len(use)
    for day,q in use.groupby(use.mjd.astype(int)):
        if len(q)<2:continue
        j,k=q.index[[0,-1]]
        print(day,len(q),'measured',AS*norm(v[k]-v[j]),'predicted',AS*norm(u[k]-u[j]),
              'difference',AS*norm((v[k]-v[j])-(u[k]-u[j])),flush=True)
    b=pd.concat([a[['mjd','ra','dec']],use[['mjd','ra','dec']]],ignore_index=True)
    sigma=np.r_[a.sigma_arcsec.values,np.full(len(use),.18)]
    g=Fit(b.mjd.values,'W84',b.ra.values,b.dec.values,sigma,epoch=f.epoch).solve(f.state)
    print('accepted',len(use),'nights',use.mjd.astype(int).nunique(),'extra days',a.mjd.min()-use.mjd.min(),
          'overall arc',np.ptp(b.mjd),'rms',g.rms,'maximum',max(norm(g.res)),'chi2',g.chi2,'dof',len(b)*2-6,flush=True)
    print(elements(g.state),flush=True)
    print('max original displacement',use.sep.max(),flush=True)
    # Retain the original public arc and the DAD dates. Predict all NSC
    # coordinates without putting any of them into the orbit fit.
    old=use.id.str.startswith('FUJ')
    assert old.sum()==4 and (~old).any()
    fitdata=pd.concat([a[['mjd','ra','dec']],use.loc[old,['mjd','ra','dec']]],ignore_index=True)
    t=use.loc[~old]
    model=Fit(fitdata.mjd.values,'W84',fitdata.ra.values,fitdata.dec.values,
              np.r_[a.sigma_arcsec.values,np.full(old.sum(),.18)],epoch=f.epoch,
              limits=(d.mjd.min()-3,a.mjd.max()+2)).solve(f.state)
    pred=model.predict(t.mjd.values,'W84')[0]
    err=AS*norm(vec(*pred.T)-vec(t.ra,t.dec))
    print('omitted NSC',len(err),'RMS',np.sqrt(np.mean(err**2)),'maximum',max(err))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--search',type=int,default=0)
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.search:search(a.search)
    report(a.freeze)
