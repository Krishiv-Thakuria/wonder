"""Independent identification tests on the extended 90-field ZTF parallax sample."""
import parallax_ztest as z
from parallax_field import where,estimate
from pathlib import Path
from sky import vec,norm,AS
import pandas as pd,numpy as np,argparse
archive=Path('measurements')/'ninety'
def freeze():
    archive.mkdir(exist_ok=True)
    z.saved=archive
    z.freeze(90)
    rows=[]
    for p in sorted(where.glob('*.csv')):
        i,j,name=p.stem.split('-')
        if not 18<=int(i)<90:continue
        b=pd.read_csv(p)
        rows.append(b[['candid','body','mjd','jplra','jpldec','miss']].assign(tile=int(i),trial=int(j)))
    pd.concat(rows,ignore_index=True).to_csv(archive/'ephemerides.csv',index=False)
def check(live=False):
    z.saved=archive
    b=pd.read_csv(archive/'ephemerides.csv')
    d=pd.read_csv(archive/'ztf-parallax-alerts.csv')
    v=pd.read_csv(archive/'ztf-parallax-arcs.csv')
    new=v[(v.tile>=18)&(v.sep>10)]
    print('fits',len(v),'distant controls',sum(v.sep<10),'distinct bodies',v[v.sep<10].nearest.nunique(),'further untagged',len(new))
    stats=[]
    for r in new.itertuples():
        y=d[(d.tile==r.tile)&d.oid.isin(r.ids.split())].drop_duplicates('candid').sort_values('mjd')
        k=b[(b.tile==r.tile)&(b.trial==r.trial)]
        assert set(k.candid)==set(y.candid)
        w=k.merge(y[['candid','mjd','ra','dec']],on='candid',validate='many_to_one')
        np.testing.assert_allclose(w.mjd_x,w.mjd_y,rtol=0,atol=.0000002)
        sep=AS*norm(vec(w.ra,w.dec)-vec(w.jplra,w.jpldec))
        np.testing.assert_allclose(sep,w.miss,atol=.0001)
        if live:
            import time
            where.mkdir(exist_ok=True,parents=True)
            for body in sorted(k.body.unique()):
                h=estimate(y,body)
                print('live',body,h[h.miss<1.5].miss.round(4).tolist(),flush=True)
                time.sleep(27)
        w=w[sep<1.5].sort_values('miss').drop_duplicates('candid')
        assert len(y)==r.n and len(w)>0
        stats.append(dict(tile=r.tile,trial=r.trial,n=len(y),found=len(w),worst=max(w.miss),bodies=' / '.join(sorted(w.body.unique()))))
    a=pd.DataFrame(stats)
    print(a.round(4).to_string(index=False))
    print('appearances',a.n.sum(),a.found.sum(),'complete',sum(a.n==a.found),'distinct matched',
        b[b.miss<1.5].candid.nunique(),'distinct asteroids',b[b.miss<1.5].body.nunique(),flush=True)
    return z.test()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    check(a.live)
