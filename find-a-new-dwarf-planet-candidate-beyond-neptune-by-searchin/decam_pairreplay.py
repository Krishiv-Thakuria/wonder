"""Check five competing linkages at the same two dates and compare fixed-position controls."""
from pathlib import Path
from decam_pairwindows import points,work,all_visits,profile,footprint
from decam_pairpixels import anchors
from decam_pairstack import summarize,separation
from decam_pairtractor import match,AS,vec,norm
from canfind_profile import predict,tdb,observer,statecols
import shutil,argparse
import numpy as np,pandas as pd

folder=Path('measurements')/'angular-pairs'/'1053'
def freeze():
    w=work/'1053'
    p=w/'pair-anchors'
    folder.mkdir(exist_ok=True,parents=True)
    used=set()
    for name in ['checks.csv','measure.csv.gz','pairs/measure.csv.gz']:
        f=folder/name
        f.parent.mkdir(exist_ok=True)
        shutil.copyfile(w/name,f)
        if name.endswith('.gz'):used.update(pd.read_csv(f).exposure)
    for h in [p/'tractor.csv',p/'near-0.csv.gz',p/'near-2.csv.gz',*sorted(p.glob('*-sky.csv.gz'))]:
        shutil.copyfile(h,folder/h.name)
    for j in range(5):
        d=pd.read_csv(w/f'pair-{j}'/'visits.csv')
        v=pd.read_csv(w/f'pair-{j}'/'motion.csv')
        used.update(d[abs(d.mid-v.mjd.mean())<75].exposure)
    ex=all_visits()
    ex[ex.exposure.isin(used)].to_csv(folder/'visits.csv',index=False)
def compare(d,a,s):
    t=abs(a.mjd.to_numpy()[:,None]-d.mjd.to_numpy())
    near=d.iloc[t.argmin(axis=1)]
    mid=a.mjd+near.exptime.to_numpy()/172800.
    ok=t.min(axis=1)<.00010+.76*a.deltamjd
    b=a[ok].copy()
    if not len(b):return
    u=predict(s[statecols].to_numpy(),tdb(mid[ok].to_numpy())-s.epoch.iloc[0],observer(mid[ok].to_numpy(),'W84'))[0]
    err=AS*norm(u-vec(b.ra,b.dec))
    print('additional dates',d.night.nunique(),'epochs',len(d),'closest catalog entry',err.min())
    assert err.min()>1.
def replay():
    ex=pd.read_csv(folder/'visits.csv')
    x=anchors(folder,ex)
    ref=match(x,pd.read_csv(folder/'tractor.csv'))
    print('inside 0.2 arcsec',sum(ref.sep<.2))
    d=pd.read_csv(folder/'checks.csv')
    m=points(folder,ex)
    for j,r in d.iloc[:5].iterrows():
        z=m[m.objectid.isin([r['first'],r.second])].sort_values('mjd')
        assert z.expnum.is_unique and len(z)==r.n
        v=profile(z,nr=1180,nv=43)
        v=v[v.delta<9]
        s=v.iloc[np.linspace(0,len(v)-1,min(1050,len(v)),dtype=int)]
        print('pair',j,len(z),'grid RMS',s.rms.min(),'range',s.r.min(),s.r.max(),'H',s.H.min(),s.H.max())
        e=footprint(z,s,ex)
        assert set(e.night).isdisjoint((z.mjd-.6).astype(int))
        compare(e[abs(e.mid-z.mjd.mean())<75],pd.read_csv(folder/('near-0.csv.gz' if j<2 else 'near-2.csv.gz')),s)
        for name in z.objectid.unique():
            f=folder/(name+'-sky.csv.gz')
            if not f.exists():continue
            sky=pd.read_csv(f)
            ctr=x[x.name==name].iloc[0]
            assert sky.exp.is_unique and abs(sky.mjd-ctr.mjd).min()>2.
            gap=separation(sky,s,[ctr.ra,ctr.dec])
            print(name,'minimum separation of sampled predictions from source',gap.min())
            assert gap.min()>200.
            summarize(sky)
            unseen=sky[~(sky.mjd-.6).astype(int).isin((z.mjd-.6).astype(int))]
            if len(unseen)<len(sky):
                print('also remove the companion night')
                summarize(unseen)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    replay()
