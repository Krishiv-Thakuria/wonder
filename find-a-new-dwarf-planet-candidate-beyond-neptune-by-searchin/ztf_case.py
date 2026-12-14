"""Replay the sparse Sedna control, the other five-position refits and offsets."""
import tempfile
from pathlib import Path
import numpy as np,pandas as pd
from ztf_sparse import build,trial,fitall
from ztf_extra import offsets,match,build as make_predictor
from ztf_follow import report
from ztf_identify import check
from ztf_controls import truth
from ztf_sweep import fields,root
from known import Catalog

saved=Path('measurements')


def run():
    def read(key):return pd.read_csv(saved/('sparse-'+key+'.csv'),dtype={'ssnamenr':str})
    z,b,h,s,t=[read(k) for k in ['photometry','trials','nearby','solar','refit']]
    dist=np.linalg.norm(h[['dx','dy']].values[:,None,:]-offsets,axis=-1)
    assert np.array_equal(h.control,dist.argmin(axis=1))
    keep=h[dist.min(axis=1)<2.5]
    n=keep.groupby('control').size().reindex(range(9),fill_value=0)
    print('center and eight offsets',n.tolist(),'mean',n.iloc[1:].mean())
    assert set(keep[keep.control==0][['trial','id']].itertuples(index=False,name=None))==set(
        b[~b.control][['trial','other']].itertuples(index=False,name=None))
    d=z[['id','mjd','ra','dec']].sort_values('mjd').reset_index(drop=True)
    d['V']=20.
    root.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        p=Path(tmp)
        f=build(p)
        q,_=trial(f,d,fields()[1][:2],p/'trial.tmp')
        a=fitall(d,q,fields()[1][:2])
        a['ids']=[' '.join(x) for x in d.id.to_numpy()[a[['i','j','k','l']].values]]
        assert set(b.ids)<=set(a.ids)
        x=match(make_predictor(p),d,a,fields()[1],p)[0]
        actual=set(zip(a.ids.to_numpy()[x.trial],x.id))
        assert all((r.ids,r.other) in actual for r in b[~b.control].itertuples())
        print('recovered all short-listed seeds and central matches from the small subset')
    w=report(b,z)
    assert np.max(abs(w.rms-t.rms))<1.e-5
    ids=b[b.control].ids.iloc[0].split()
    sep,_=truth(Catalog(),1,z.set_index('id').loc[ids])
    print('Sedna catalog separations',sep.round(4))
    tests=check(z,s,w)
    other=tests[~tests.trial.isin(b[b.control].trial)].drop_duplicates('ids')
    print('independent ID sets outside control',len(other),'multiple designations',sum(other.objects>1))
    assert len(other)==24 and other.objects.min()>1


if __name__=='__main__':run()
