"""Replay the 55 ambiguous multi-season fits and the unused February exposure."""
from decam_angularstitch import singles,combine,clusters,profile
from decam_angularholdout import *
from reflex_inner import ephemeris
from contextlib import redirect_stdout
import argparse,shutil,tempfile,io
archive=Path('measurements')/'angular-stitch'
key='119349_8474'
def freeze():
    ex=all_visits()
    used=set()
    w=singles/'stitch'/key
    l=w/'long'
    files=[singles/f for f in ['selected.csv','close.csv.gz','stitch/0/measure.csv.gz']]
    files.extend((singles/'stitch').glob('W84-2007TC116*.txt'))
    files.extend(w/f for f in ['measure.csv.gz','plan.csv','others.csv.gz'])
    files.extend(l/f for f in ['visits.csv','three/tests.csv','three/measure.csv.gz','three/orbits.csv'])
    files.extend(l.glob('other-*.csv.gz'))
    for f in files:
        dest=archive/f.relative_to(singles)
        dest.parent.mkdir(parents=True,exist_ok=True)
        if f.suffix=='.txt':
            dest.write_text('\n'.join(line.rstrip() for line in f.read_text().splitlines())+'\n')
        else:shutil.copyfile(f,dest)
        if f.name in ('measure.csv.gz','plan.csv'):used.update(pd.read_csv(f).exposure)
    ex[ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
def verification(ex):
    h=pd.read_csv(archive/'selected.csv')
    a=pd.read_csv(archive/'close.csv.gz')
    t,b=next((t,b) for t,b in clusters(h,a) if t.id=='100082_8289')
    m=pd.read_csv(archive/'stitch'/'0'/'measure.csv.gz')
    x=timed(m[m.objectid.isin(b.id)],ex)
    rd=ephemeris('2007 TC116',x.mjd.to_numpy(),'W84',archive/'stitch')
    err=AS*norm(vec(*rd.T)-vec(x.ra,x.dec))
    print('asteroid control',len(x),'median and maximum',np.median(err),max(err))
    assert len(x)==46 and max(err)<.24
def replay(w,ex):
    raw=archive/'stitch'/key
    p=w/'long'
    u=p/'three'
    u.mkdir(parents=True)
    for f in ['plan.csv','others.csv.gz']:shutil.copyfile(raw/f,w/f)
    for f in list((raw/'long').glob('other-*.csv.gz'))+[raw/'long'/'visits.csv']:shutil.copyfile(f,p/f.name)
    x=next(x for t,x,r in combine(archive,ex) if t.id==key)
    y=timed(pd.read_csv(raw/'measure.csv.gz'),ex)
    z=pd.concat([x,y[abs(y.mjd-x.mjd.mean())<10]]).sort_values('mjd')
    assert z.expnum.is_unique and len(z)==42
    print('positions',len(z),'span',np.ptp(z.mjd.to_numpy()))
    r=profile(z,nr=840,nv=25)
    r=r[r.delta<9].iloc[::4]
    r.to_csv(p/'family.csv',index=False)
    z.to_csv(p/'motion.csv',index=False)
    # Use the same decimal round-trip as the discovery run for the profile.
    z=pd.read_csv(p/'motion.csv')
    r=pd.read_csv(p/'family.csv')
    d=prepare(p)
    a=seeds(z,r,d)
    b=pairs(a,r,d)
    q=shortlist(b)
    print('catalog',len(d),'tried',len(a),'pass',sum(a.rms<.32),'pairs',len(b),'ranked',len(q))
    published=raw/'long'/'three'
    tests=pd.read_csv(published/'tests.csv')
    print('ranking overlap',len(set(q.key)&{tuple(sorted(c)) for c in tests[['seed','other']].to_numpy()}))
    # Verify the archived trials even if numerical ties change the ranking.
    assert set(tests.seed)<=set(a.id)
    a[a.id.isin(tests.seed)].to_csv(u/'seed.csv',index=False)
    for f in ['tests.csv','measure.csv.gz']:shutil.copyfile(published/f,u/f)
    fits=assess(p,u,ex)
    assert len(fits)==55
    order=['seed','other']
    cols=['rms','r','H']
    np.testing.assert_allclose(fits.sort_values(order)[cols],pd.read_csv(published/'orbits.csv').sort_values(order)[cols],atol=.001,rtol=.001)
    fits.to_csv(u/'orbits.csv',index=False)
    report=audit(w,ex)
    assert report.margin.min()>100 and report.gap.min()>3
    print('passed')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    ex=pd.read_csv(archive/'visits.csv')
    verification(ex)
    with tempfile.TemporaryDirectory() as tmp:replay(Path(tmp),ex)
