"""Verify proposed measurements through disjoint seasons of two known bodies."""
from decam_angulargraph import groups,points,work
from canfind_chain import *
archive=Path('measurements')/'angular-seasons'
targets=[(1016,2,'2026-EL144'),(1004,1,'2015-HD195')]
def freeze(archive=archive,targets=targets):
    ex=all_visits()
    used=set()
    for i,k,name in targets:
        w=work/str(i)
        src=w/('match-'+name)/str(k)
        p=archive/name
        for d,items in ((w,['checks.csv','measure.csv.gz','pairs/measure.csv.gz']),
                        (src,['state.csv','arc.csv','new.csv']+['forecast/'+f.name for f in (src/'forecast').glob('*.csv*')])):
            for filename in items:
                if not (d/filename).exists():continue
                dest=p/filename
                dest.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(d/filename,dest)
                if dest.name in ('measure.csv.gz','plan.csv'):used.update(pd.read_csv(dest).exposure)
    ex[ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
def verify(w,k,ex,step=1.):
    seed=groups(pd.read_csv(w/'checks.csv'))[k]
    m=points(w,ex)
    q=m[m.objectid.isin(seed)].sort_values('mjd')
    a=pd.read_csv(w/'new.csv').sort_values('mjd')
    assert list(a.measid)==list(q.measid)
    np.testing.assert_allclose(a[['ra','dec','mjd','sig']],q[['ra','dec','mjd','sig']],rtol=0,atol=1.e-8)
    f,z,y=join(w,ex,step)
    new=z[z.measid.notna()].copy()
    pub=z[z.measid.isna()].copy()
    assert negative(f.state[None])[0] and new.measid.is_unique and new.expnum.is_unique
    print('all',len(z),'days',np.ptp(z.mjd.to_numpy()),'new',len(new),'years',new.groupby('year').size().to_dict())
    if (pub.code=='W84').any():
        sec=86400.*np.min(abs(pub[pub.code=='W84'].mjd.to_numpy()[:,None]-new.mjd.to_numpy()))
        print('min epoch gap in seconds from published W84',sec)
        assert sec>100.
    b=ex.set_index('exposure').loc[new.exposure]
    np.testing.assert_allclose(new.mjd,b.mjd+b.exptime/172800.,rtol=0,atol=1.e-8)
    print('new on separate nights',(new.mjd-.6).astype(int).nunique(),'flags',new['flags'].value_counts().to_dict())
    plan=pd.read_csv(w/'forecast'/'plan.csv')
    print('predictions',len(plan),'nights',plan.night.nunique(),'first-stage offsets of accepted measurements',y[y.use].stage1.max())
    # Conditional on selection. Initialize with the multi-night profile.
    if new.year.nunique()>=3:
        initial=profile(q,nr=485,nv=25).iloc[0]
        g=Fit(new.mjd,new.code,new.ra,new.dec,new.sig,epoch=initial.epoch,limits=(55000.,62000.)).solve(initial[statecols].to_numpy(float))
        err,sigma=residual(g,pub)
        print('new only',g.rms,'bound',negative(g.state[None])[0],'predict published',len(pub),'max',max(err),'median',np.median(err),'major',max(sigma))
        clean=new[new['flags']==0]
        if len(clean)<len(new):
            g=Fit(clean.mjd,clean.code,clean.ra,clean.dec,clean.sig,epoch=initial.epoch,limits=(55000.,62000.)).solve(initial[statecols].to_numpy(float))
            err,sigma=residual(g,pub)
            print('unflagged',len(clean),g.rms,'predict published',len(pub),'max',max(err),'major',max(sigma))
    return z
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    ex=pd.read_csv(archive/'visits.csv')
    for i,k,name in targets:verify(archive/name,k,ex)
