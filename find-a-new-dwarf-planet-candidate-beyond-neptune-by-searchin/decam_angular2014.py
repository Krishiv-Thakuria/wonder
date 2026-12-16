"""Test three possible DECam links to short 2026 arcs, preserving selection order."""
from decam_angularseasons import *
from contextlib import redirect_stdout
import io

base=Path('measurements')/'angular-2014'
jobs=[(1048,1,'2026-GY26'),(1048,2,'2026-GU23'),(1048,0,'2026-EL146')]

def refit(x,f):
    g=Fit(x.mjd,x.code,x.ra,x.dec,x.sig,epoch=f.epoch,limits=(55000.,62000.))
    return g.solve(f.state)

def examine(w,k,ex):
    keys=groups(pd.read_csv(w/'checks.csv'))[k]
    pts=points(w,ex)
    src=pts[pts.objectid.isin(keys)].sort_values('mjd')
    pub=pd.read_csv(w/'arc.csv',dtype={'code':str}).assign(sig=.16)
    old,f,x=compare(w)
    assert x.extra.all() and negative(f.state[None])[0]
    assert list(src.measid)==list(x.sort_values('mjd').measid)
    cols=['ra','dec','mjd','sig']
    np.testing.assert_allclose(src[cols],x.sort_values('mjd')[cols],rtol=0,atol=1.e-8)
    # Extend the numerical integration limits before evaluating other seasons.
    f=refit(pd.concat([pub,x],ignore_index=True),f)
    forecast=w/'forecast'
    plan=pd.read_csv(forecast/'plan.csv')
    print('visits',len(plan),'on',plan.night.nunique(),'nights')
    if (forecast/'measure.csv.gz').exists():
        y=timed(pd.read_csv(forecast/'measure.csv.gz'),ex).assign(code='W84')
        y=y[~y.measid.isin(x.measid)].drop_duplicates('measid').copy()
        y['first'],y['sig1']=residual(f,y)
        # Exploratory relaxation after inspecting the coherent 2013 residuals.
        early=y[(y.mjd<56658.)&(y['first']<np.maximum(1.15,y.sig1))]
        g=refit(pd.concat([pub,x,early],ignore_index=True),f)
        y['second'],y['sig2']=residual(g,y)
        y['selected']=y.second<.45
        print(y[['expnum','mjd','flags','V','first','sig1','second','sig2','selected']].sort_values('mjd').round(4).to_string(index=False))
        print('2013 training',len(early),'retained',early.measid.isin(y[y.selected].measid).sum())
        d=pd.concat([x,y[y.selected]],ignore_index=True)
    else:
        d=x.copy()
    return test(pub,x,d,f,ex)

def test(pub,x,d,f,ex):
    d=d.sort_values('mjd').copy()
    d['year']=pd.to_datetime(d.mjd,unit='D',origin='1858-11-17').dt.year
    assert d.measid.is_unique and d.expnum.is_unique and d.code.eq('W84').all()
    b=ex.set_index('exposure').loc[d.exposure]
    np.testing.assert_allclose(d.mjd,b.mjd+b.exptime/172800.,rtol=0,atol=1.e-8)
    assert np.min(abs(pub.mjd.to_numpy()[:,None]-d.mjd.to_numpy()))>1.
    print('archival',len(d),'nights',(d.mjd-.6).astype(int).nunique(),'years',d.groupby('year').size().to_dict(),'flags',d['flags'].value_counts().to_dict())
    joint=pd.concat([pub,d],ignore_index=True)
    r=refit(joint,f)
    assert negative(r.state[None])[0]
    print('joint',len(joint),'rms',r.rms,'max',max(norm(r.res)),'days',np.ptp(joint.mjd.to_numpy()))
    print('elements',elements(r.state))
    # These omission diagnostics use the joint solution as the starting point.
    for year,t in d.groupby('year'):
        q=refit(joint[joint.year.ne(year)|joint.year.isna()],r)
        err,sig=residual(q,t)
        print('omit',year,len(t),'max',max(err),'major',max(sig))
    if d.year.nunique()>=2:
        # No 2026 positions or catalog state in this initialization or fit.
        # Object and observation selection did use the published information.
        h=profile(x,nr=410,nv=25).iloc[0]
        for label,z in [('archival',d),('flags zero',d[d['flags']==0])]:
            if label=='flags zero' and len(z)==len(d):continue
            t=Fit(z.mjd,z.code,z.ra,z.dec,z.sig,epoch=h.epoch,limits=(55000.,62000.)).solve(h[statecols].to_numpy(float))
            err,sig=residual(t,pub)
            print(label,len(z),'rms',t.rms,'bound',negative(t.state[None])[0],'predict',len(pub),'max',max(err),'median',np.median(err),'major',max(sig))
    return pub,x,d,r

def earlier(w,ex):
    prior=Path('measurements')/'angular-matches'
    p=prior/w.name
    with redirect_stdout(io.StringIO()):
        z=verify(p,0,pd.read_csv(prior/'visits.csv'),.40)
    s=pd.read_csv(p/'state.csv').iloc[0]
    g=Fit(z.mjd,z.code,z.ra,z.dec,z.sig,epoch=s.epoch,limits=(55000.,62000.)).solve(s[statecols].to_numpy(float))
    x=pd.read_csv(w/'new.csv')
    assert set(x.measid).isdisjoint(z.measid)
    print('prior solution predicts',len(x),'max',max(residual(g,x)[0]))
    pub=z[z.measid.isna()]
    d=pd.concat([z[z.measid.notna()],x],ignore_index=True)
    visits=pd.concat([pd.read_csv(prior/'visits.csv'),ex]).drop_duplicates('exposure')
    return test(pub,x,d,g,visits)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze(base,jobs)
    ex=pd.read_csv(base/'visits.csv')
    seen=set()
    for i,k,name in jobs:
        w=base/name
        print(name,flush=True)
        pub,x,d,r=examine(w,k,ex)
        assert set(d.measid).isdisjoint(seen)
        seen.update(d.measid)
        if name=='2026-EL146':
            _,_,previous,_=earlier(w,ex)
            assert set(previous.measid)<=set(d.measid)
            print('shared with previous report',len(previous)-len(x))
            new=set(d.measid)-set(previous.measid)
            print('other dates beyond the 8 seeds',len(new))
    assert len(seen)==78
    print('unique proposed measurements',len(seen))
