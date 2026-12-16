"""Reproduce the two five-night arcs from real unlinked NSC DR2 objects."""
from decam_fragmentomit import *
import tempfile,shutil,argparse
from pathlib import Path
archive=Path('measurements')/'fragment-stare'
def freeze():
    w=store/'0'
    ex=all_visits()
    files=['raw.csv.gz','measure.csv.gz','others.csv.gz','nearby/measure.csv.gz']
    used=set()
    for file in files:
        (archive/file).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(w/file,archive/file)
        if file.endswith('measure.csv.gz'):used.update(pd.read_csv(w/file).exposure)
    for p in w.glob('track-*/plan.csv'):
        used.update(pd.read_csv(p).exposure)
    t=pd.read_csv(w/'raw.csv.gz').mjd.median()
    ex[(abs(ex.mjd-t)<.6)|ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
    for k in (2,3):
        p=w/('track-'+str(k))
        z=packet(p,ex)
        z[['measid','mjd','ra','dec','expnum','V','sig']].to_csv(archive/('arc-'+str(k)+'.csv'),index=False)
def replay(w):
    shutil.copytree(archive,w)
    ex=pd.read_csv(w/'visits.csv')
    h=choose(w,ex)
    assert len(h)==31 and h.ndet.sum()==95
    assert set(h.id)==set(pd.read_csv(w/'measure.csv.gz').objectid)
    a=assess(w,ex)
    assert len(a)==4
    groups=analyze(w,ex,Catalog())
    d=pd.read_csv(w/'others.csv.gz')
    # All discovery catalog packets are frozen. Membership of the nearest
    # sample can depend on floating-point ties. Test the overlap separately.
    parts=[]
    for p,y in groups:
        b=nb.match(p,d)
        if len(b):parts.append(b[b.ratio<3.75].head(45))
    h=pd.concat(parts).sort_values('ratio').drop_duplicates('id').head(136)
    m=pd.read_csv(w/'nearby'/'measure.csv.gz')
    print('prioritized groups',len(h),'archived groups',m.objectid.nunique(),'overlap',len(set(h.id)&set(m.objectid)))
    fit(w,ex)
    for k,n in [(2,63),(3,35)]:
        p=w/('track-'+str(k))
        x=packet(p,ex)
        assert len(x)==n and set(x.measid)==set(pd.read_csv(archive/('arc-'+str(k)+'.csv')).measid)
        a=test(x)
        print('track',k)
        print(a.round(4).to_string(index=False))
        assert len(a)==6 and a.iloc[0].ecc<1 and a.iloc[0].rms<.16
        assert a.gridMax.max()<.57 and a.worst.max()<.80
    print('passed')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    if parser.parse_args().freeze:freeze()
    with tempfile.TemporaryDirectory() as tmp:replay(Path(tmp)/'0')
