"""Test DECam associations to four other published short arcs, with year omissions."""
from canfind_chain import *
archive=Path('measurements')/'canfind-set'
targets=[21783,365680,403831,55600]
def freeze():
    archive.mkdir(exist_ok=True)
    exp=set()
    for k in targets:
        w=folder/'identify'/str(k)
        p=archive/str(k)
        (p/'forecast').mkdir(exist_ok=True,parents=True)
        for name in ['arc.csv','state.csv','new.csv']:
            shutil.copyfile(w/name,p/name)
        for f in (w/'forecast').glob('*.csv*'):
            shutil.copyfile(f,p/'forecast'/f.name)
        for f in [p/'new.csv',p/'forecast'/'measure.csv.gz',p/'forecast'/'plan.csv']:
            if f.exists():exp.update(pd.read_csv(f).exposure)
    ex=all_visits()
    ex[ex.exposure.isin(exp)].to_csv(archive/'visits.csv',index=False)
    h=pd.read_csv(folder/'isolated.csv')
    h[h.id.isin(targets)].to_csv(archive/'isolated.csv',index=False)
def verify(k,ex,h):
    w=archive/str(k)
    name=pd.read_csv(w/'state.csv').iloc[0].body
    old,g,x=compare(w)
    arc=pd.read_csv(w/'arc.csv',dtype={'code':str}).assign(sig=.16)
    assert set(arc.code)=={'X05'}
    def fit(d,s):
        return Fit(d.mjd,d.code,d.ra,d.dec,d.sig,epoch=g.epoch,limits=(55000.,62000.)).solve(s)
    seed=x[x.extra&(x['flags']==0)].copy()
    z=pd.concat([arc,seed],ignore_index=True)
    f=fit(z,g.state)
    path=w/'forecast'/'measure.csv.gz'
    if path.exists():
        y=timed(pd.read_csv(path),ex).assign(code='W84')
        y=y[~y.measid.isin(x.measid)].drop_duplicates('measid').copy()
        for cutoff in [1.,.5]:
            if y.empty:break
            y['error'],y['major']=residual(f,y)
            y['use']=(y.error<cutoff)&(y['flags']==0)&(abs(y.V-seed.V.median())<1.2)
            print('gate',cutoff,y[['measid','mjd','V','flags','error','major','use']].round(4).to_string(index=False))
            if not any(y.use):break
            z=pd.concat([z,y[y.use]],ignore_index=True)
            f=fit(z,f.state)
            y=y[~y.use].copy()
    z['year']=pd.to_datetime(z.mjd,unit='D',origin='1858-11-17').dt.year
    early=z[z.code=='W84'].copy()
    assert early.measid.is_unique and early.expnum.is_unique and early.mjd.max()<arc.mjd.min()
    assert negative(f.state[None])[0]
    a=ex.set_index('exposure').loc[early.exposure]
    np.testing.assert_allclose((a.mjd+a.exptime/172800.).to_numpy(),early.mjd,rtol=0,atol=2.e-8)
    print('final',name,len(arc),len(early),'nights',int((early.mjd-.6).astype(int).nunique()),'span',np.ptp(z.mjd.to_numpy()),'rms',f.rms,'max',max(norm(f.res)))
    print({j:round(v.item(),6) for j,v in elements(f.state).items()})
    if len(h):print('ITF matches',set(h.name.str.strip()),residual(f,h.assign(code='W84'))[0])
    for yr,test in early.groupby('year'):
        train=z[z.year!=yr]
        leave=fit(train,f.state)
        err,sig=residual(leave,test)
        print('omit',yr,len(test),'max',max(err),'major',max(sig))
    if early.year.nunique()>=3:
        # Conditional check after selection. Do not start from the joint solution.
        trial=profile(seed,nr=320,nv=21).iloc[0]
        rev=Fit(early.mjd,early.code,early.ra,early.dec,early.sig,epoch=trial.epoch,limits=(55000.,62000.)).solve(trial[statecols].to_numpy(float))
        err,sig=residual(rev,arc)
        print('DECam only',name,rev.rms,'bound',negative(rev.state[None])[0],'Rubin max',max(err),'major',max(sig))
    return f,z
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    ex=pd.read_csv(archive/'visits.csv')
    h=pd.read_csv(archive/'isolated.csv')
    for k in targets:verify(k,ex,h[h.id==k])
