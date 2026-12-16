"""Rebuild and check earlier-season triplets along the bright part of the 44-point family."""
from decam_brightgravity import *
from decam_angularverify44 import initial,frozen,profile
from decam_angularunused import forecasts
import tempfile,shutil,argparse
archive=Path('measurements')/'bright-44'
def freeze():
    inputs=['visits.csv','first/tests.csv','first/measure.csv.gz','final/nominations.csv','final/measure.csv.gz','final/summary.csv']
    inputs+=[f.name for f in sorted(base.glob('other-*.csv.gz'))]
    used=set()
    for name in inputs:
        (archive/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(base/name,archive/name)
        if name.endswith('measure.csv.gz'):used.update(pd.read_csv(base/name).exposure)
    ex=all_visits()
    ex[ex.exposure.isin(used)].to_csv(archive/'exposures.csv',index=False)
def replay(w):
    z,ex=initial()
    p=w/'bright'
    shutil.copytree(archive,p)
    ex=pd.concat([ex,pd.read_csv(p/'exposures.csv')]).drop_duplicates('exposure')
    for name in ['plan.csv','others.csv.gz']:shutil.copyfile(frozen/name,w/name)
    z.to_csv(p/'motion.csv',index=False)
    x=pd.read_csv(p/'motion.csv')
    r=profile(x,nr=1180,nv=39)
    r=r[r.delta<9]
    s=r.iloc[np.linspace(0,len(r)-1,720,dtype=int)]
    s[s.H<5.8].to_csv(p/'family.csv',index=False)
    s=pd.read_csv(p/'family.csv')
    assert len(s)==236
    d=prepare(p)
    a=seeds(x,s,d)
    b=pairs(a,s,d)
    print('entries',len(d),'refined',len(a),'pass',sum(a.rms<.32),'directed pairs',len(b),flush=True)
    a.to_csv(p/'bridge.csv.gz',index=False)
    b.to_csv(p/'repeats.csv',index=False)
    # The initial 22 fits came from just the first three query windows.
    first=p/'first'
    ids=set()
    for k in (57451,57186,56802):ids.update(pd.read_csv(p/f'other-{k}.csv.gz').id)
    q=shortlist(b[b.seed.isin(ids)&b.other.isin(ids)])
    t=pd.read_csv(first/'tests.csv')
    overlap=len(set(q.key)&{tuple(sorted(u)) for u in t[['seed','other']].to_numpy()})
    print('shortlist overlap',overlap,len(t))
    a[a.id.isin(t.seed)].to_csv(first/'seed.csv',index=False)
    f=assess(p,first,ex)
    f.to_csv(first/'orbits.csv',index=False)
    assert len(f)==22
    h=forecasts(w,ex,'bright','first')
    print('closest in early 2019',h.gap.min())
    assert h.gap.min()>11.7
    y=predict_visits(p,ex)
    raw=pd.concat([pd.read_csv(g) for g in sorted(p.glob('other-*.csv.gz'))]).drop_duplicates('id')
    other=compare(y,raw)
    assert other.gap.min()>3.6 and other[other.good].gap.min()>12.6
    run_test(p)
    a=pd.read_csv(p/'predicted.csv')
    trials=pd.read_csv(p/'final'/'nominations.csv')
    cols=['seed','other','third']
    q=set(map(tuple,a[a.miss<4.5][cols].to_numpy()))
    print('prediction overlap',len(q&set(map(tuple,trials[cols].to_numpy()))),len(trials),flush=True)
    # Fit the archived selection even if a near tie changed the rank.
    b=assess_trios(p,ex,'final')
    assert len(b)==18
    cols=['train','test','extra','H']
    np.testing.assert_allclose(b[cols],pd.read_csv(p/'final'/'summary.csv')[cols],rtol=.002,atol=.001)
    assert not ((b.train<.8)&(b.test<1.)).any()
    print('passed',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    if parser.parse_args().freeze:freeze()
    with tempfile.TemporaryDirectory() as tmp:replay(Path(tmp))
