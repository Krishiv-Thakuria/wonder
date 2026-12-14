"""Predict independent alerts outside the original cone of singletons."""
import argparse,time,json
from pathlib import Path
import numpy as np,pandas as pd
from ztf_sparse import base
from ztf_nightly import positions,grid,get,query,dest
from ztf_extra import match,build,keys,cols
from sky import vec,norm,AS
from orbit import Fit
from ztf_fit import site,predict,fit


def search(i=1,radius=20.):
    w=base/f'{i:03d}'
    where=dest/f'{i:03d}'/'outside'
    where.mkdir(exist_ok=True,parents=True)
    f=build(where,coarse=radius)
    a=pd.read_csv(w/'a.csv.gz')
    b=pd.read_csv(w/'d.csv.gz')
    center=grid()[i]
    d=positions(get(query(*center)))
    d=d[norm(vec(d.ra,d.dec)-vec(*center[:2]))*AS>1.5*3600].reset_index(drop=True)
    assert not set(d.id)&set(b.id)
    assert all(' '.join(x)==y for x,y in zip(b.id.to_numpy()[a[keys].values],a.ids))
    h,s=match(f,d,a,center,where,window=2600.,seeds=b)
    if not len(h):return a,b,d,h,s
    h['other']=h.id
    h=h.merge(d[['id','ra','dec','mjd','ndet']],on='id',how='left')
    print('seeds',len(a),'tests',len(d),'predictions',s.tolist())
    print('controls',h[h.sep<2.5].groupby('control').size().reindex(range(9),fill_value=0).to_list())
    print(h.sort_values('sep').head(8).round(6).to_string(index=False))
    if radius!=20.:return a,b,d,h,s
    h.to_csv(where/'hits.csv',index=False)
    d.to_csv(where/'outside.csv',index=False)
    a.iloc[h.trial].assign(trial=h.trial.values).to_csv(where/'seeds.csv',index=False)
    (where/'stats.json').write_text(json.dumps(dict(seeds=len(a),tests=len(d),counts=s.tolist())))


if __name__=='__main__':search()
