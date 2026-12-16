"""Reconstruct the 2016 arc, identify 2026 DO69 and test the withheld 2019 season."""
from decam_marchthird import *
from decam_march import statecols
from sky import DATA,basis,planet
from north_fields import all_visits
from pathlib import Path
from astropy.time import Time
import tempfile,shutil
pack=Path('measurements/march-DO69')

def freeze():
    pack.mkdir(exist_ok=True)
    for name in ['extra.csv.gz','motion.csv','other-possible.csv','third.csv.gz','updated.csv','DO69.csv']:
        shutil.copyfile(w/name,pack/name)
    a=[s.rstrip() for s in (DATA/'Distant.txt').read_text().splitlines() if s.startswith('K26D69O ')]
    assert len(a)==1
    (pack/'Distant.txt').write_text(a[0]+'\n')
    shutil.copyfile(DATA/'2026_DO69.obs80',pack/'2026_DO69.obs80')
    ids=set(pd.read_csv(w/'updated.csv').exposure)|set(pd.read_csv(w/'extra-visits.csv').exposure)
    q=all_visits()
    q[q.exposure.isin(ids)].to_csv(pack/'camera.csv',index=False)

def verify_rubin(p):
    rows=[]
    for line in (p/'2026_DO69.obs80').read_text().splitlines():
        assert line[5:12]=='K26D69O' and line[77:80]=='X05'
        yr,mo,day=line[15:32].split()
        t=Time(yr+'-'+mo+'-01',scale='utc').mjd+float(day)-1
        h,m,s=map(float,line[32:44].split())
        d,mm,ss=map(float,line[44:56].split())
        rows.append([t,(h+m/60+s/3600)*15,np.sign(d)*(abs(d)+mm/60+ss/3600)])
    y=pd.read_csv(p/'DO69.csv',dtype={'code':str})
    np.testing.assert_allclose(y[['mjd','ra','dec']],rows,rtol=0,atol=2.e-8)
    assert len(y)==17 and (y.code=='X05').all()
    return y.assign(sig=.16)
def old(p):
    d=pd.read_csv(p/'motion.csv')
    e=pd.read_csv(p/'camera.csv')
    y=timed(pd.read_csv(p/'extra.csv.gz'),e)
    assert len(d)==7 and len(y)==7
    a=profile(d,nr=1080,nv=35)
    a=a[a.delta<9]
    s=a.iloc[np.linspace(0,len(a)-1,672,dtype=int)]
    from season_fifth import predict
    u=predict(s[statecols].to_numpy(),tdb(y.mjd.to_numpy())-s.epoch.iloc[0],observer(y.mjd,'W84'))[0]
    ctr=np.mean(u,axis=0)
    sep=AS*norm(ctr/norm(ctr)[:,None]-vec(y.ra,y.dec))
    z=pd.concat([d,y],ignore_index=True).sort_values('mjd')
    x=pd.read_csv(p/'updated.csv')
    assert z.expnum.is_unique and set(z.measid)==set(x.measid)
    np.testing.assert_allclose(z[['ra','dec','mjd']],x[['ra','dec','mjd']],rtol=0,atol=2.e-8)
    print('extra positions',len(y),'worst offset',round(max(sep),5),'total nights',(z.mjd-.6).astype(int).nunique())
    assert max(sep)<.19
    return x.assign(code='W84')
def evaluate(p):
    x=old(p)
    y=verify_rubin(p)
    f=fit(p)
    # Open the third-season data only after both fits have been made.
    t=run(p)
    assert len(t)==3
    t=t.assign(code='W84')
    z=pd.concat([x,y],ignore_index=True)
    xy,c,_=f.predict(t.mjd,'W84')
    v=vec(*xy.T)
    delta=AS*np.einsum('nij,nj->ni',basis(v)[:,:2],vec(t.ra,t.dec)-v)
    noise=c+np.eye(2)*t.sig.to_numpy()[:,None,None]**2
    ratio=np.sqrt(np.einsum('ni,nij,nj->n',delta,np.linalg.inv(noise),delta))
    print('major axes',np.sqrt(np.linalg.eigvalsh(c)[:,1]).round(4),'normalized',ratio.round(4))
    print('offsets',delta.round(4))
    assert max(ratio)<1.6
    for idx in list(range(len(t)))+[None]:
        part=t if idx is None else t.iloc[[idx]]
        b=pd.concat([z,part],ignore_index=True)
        g=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,b.sig,epoch=f.epoch,limits=(55000.,62000.)).solve(f.state)
        if idx is not None:
            other=t.drop(t.index[idx])
            h=g.predict(other.mjd,'W84')[0]
            gap=AS*norm(vec(*h.T)-vec(other.ra,other.dec))
            print('include',part.expnum.iat[0],'other two errors',gap.round(5))
            assert max(gap)<.19
        else:
            e=elements(g.state)
            print('joint',len(b),'span',np.ptp(b.mjd.to_numpy()),'RMS',g.rms,'max',max(norm(g.res)),'chi',g.chi2)
            print('orbit', {k:round(float(v),6) for k,v in e.items()})
            assert abs(g.rms-.099168)<.0002
            # Approximate phase-uncorrected visual H from the 2016 VR images alone.
            obs=g.g.integrate(g.state,g.epoch,g.t.min()-3,g.t.max()+1)
            te=g.t[:len(x)]
            for _ in range(3):
                q=obs(te)[:,:3]
                rho=norm(q-g.obs[:len(x)])
                te=g.t[:len(x)]-rho/173.1446326846693
            r=norm(q-planet(te,10))
            H=np.median(x.V-5*np.log10(r*rho))
            print('2016 heliocentric range',round(np.median(r),4),'H',round(H,4),'at albedo .04',round(1329*10**(-H/5)/.2,2))
if __name__=='__main__':
    import sys
    if '--freeze' in sys.argv:freeze()
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        shutil.copytree(pack,p,dirs_exist_ok=True)
        evaluate(p)
