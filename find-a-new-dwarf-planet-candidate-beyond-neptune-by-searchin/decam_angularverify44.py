"""Rebuild the three-night arc, old-season short list and four unused-night tests."""
from decam_angularverify import archive,combine,singles,profile
from decam_angularunused import *
import tempfile,shutil,argparse
frozen=Path('measurements')/'angular-april'
windows=[57451,57508,57510,56769,56771,57054]
def freeze():
    w=singles/'stitch'/key
    files=['measure.csv.gz','others.csv.gz','plan.csv','long/visits.csv',
           'long/three/tests.csv','long/three/orbits.csv','long/three/measure.csv.gz']
    files+=['long/other-'+str(k)+'.csv.gz' for k in windows]
    ids=set()
    for name in files:
        (frozen/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(w/name,frozen/name)
        if 'measure.csv' in name or 'plan.csv' in name:ids.update(pd.read_csv(w/name).exposure)
    ex=all_visits()
    ex[ex.exposure.isin(ids)].to_csv(frozen/'visits.csv',index=False)
def initial():
    ex=pd.concat([pd.read_csv(g/'visits.csv') for g in (archive,frozen)]).drop_duplicates('exposure')
    x=next(x for t,x,r in combine(archive,ex) if t.id==key)
    a=timed(pd.read_csv(frozen/'measure.csv.gz'),ex)
    z=pd.concat([x,a[abs(a.mjd-x.mjd.mean())<10]]).sort_values('mjd')
    assert len(z)==44 and z.expnum.is_unique
    print('positions',len(z),'span',np.ptp(z.mjd.to_numpy()))
    return z,ex
def replay(w):
    z,ex=initial()
    shutil.copytree(frozen,w,dirs_exist_ok=True)
    p=w/'long'
    u=p/'three'
    z.to_csv(p/'motion.csv',index=False)
    z=pd.read_csv(p/'motion.csv')
    r=profile(z,nr=1180,nv=39)
    r=r[r.delta<9]
    print('grid',len(r),'r',r.r.min(),r.r.max(),'H',r.H.min(),r.H.max())
    r.iloc[np.linspace(0,len(r)-1,720,dtype=int)].to_csv(p/'family.csv',index=False)
    s=pd.read_csv(p/'family.csv')
    d=prepare(p)
    a=seeds(z,s,d)
    b=pairs(a,s,d)
    q=shortlist(b)
    tests=pd.read_csv(u/'tests.csv')
    print('catalog',len(d),'tried',len(a),'pass',sum(a.rms<.32),'pairs',len(b),'ranked',len(q))
    print('overlap',len(set(q.key)&{tuple(sorted(c)) for c in tests[['seed','other']].to_numpy()}))
    assert set(tests.seed)<=set(a.id)
    a[a.id.isin(tests.seed)].to_csv(u/'seed.csv',index=False)
    fits=assess(p,u,ex)
    assert len(fits)==55
    order=['seed','other']
    cols=['rms','r','H']
    np.testing.assert_allclose(fits.sort_values(order)[cols],pd.read_csv(u/'orbits.csv').sort_values(order)[cols],atol=.001,rtol=.001)
    fits.to_csv(u/'orbits.csv',index=False)
    result=forecasts(w,ex)
    assert result.margin.min()>15 and result.gap.min()>9.8
    assert result.night.nunique()==4 and result.id.nunique()==48
    print('passed')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    if parser.parse_args().freeze:freeze()
    with tempfile.TemporaryDirectory() as tmp:replay(Path(tmp))
