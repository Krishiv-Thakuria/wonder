"""Allow rapid gr or iz visits to seed the Galactic plane search."""
from decaps_group import multi
from ztf_sparse import seasons
from north_search import isolated
import numpy as np,pandas as pd
def groups(n):
    x=pd.concat([pd.read_csv(multi/f'{k:03d}.csv.gz',dtype={'expnum':str}).assign(tile=k) for k in range(n)],ignore_index=True)
    q=x.drop_duplicates('id').copy()
    q['field']='multi'
    q['year']=seasons(q.mjd,257.977)
    q['filter']=q.band
    q['err']=1.086/q.snr
    print('groups',len(x),len(q),'nights',q.mjd.astype(int).nunique(),flush=True)
    return q
def augment(q,n,cap):
    y=groups(n)
    b=y[(y.snr>=7)&(y.frac>.38)&y.V.between(16.,23.2)&(y.span<.91)&(y.minutes<19)].copy()
    b['score']=b.V+7*b.err+2.8*(1-b.frac)+b.span-.95
    a=q[(q.snr_avg>=6.5)&(q.fracflux_avg>.45)&(q.rchi2_avg<2.5)&(q.qf_avg>.94)&q.V.between(16,23.2)].copy()
    a['score']=a.V+7*a.err+2.8*(1-a.fracflux_avg)+abs(np.log(a.rchi2_avg))
    x=isolated(pd.concat([a,b],ignore_index=True).sort_values(['mjd','id']).reset_index(drop=True))
    x['rank']=x.groupby(['tile','year']).score.rank(method='first')
    d=x.nsmallest(cap,'rank').sort_values(['mjd','id']).reset_index(drop=True)
    print('seeds',d.field.value_counts().to_dict(),flush=True)
    z=pd.concat([q,y],ignore_index=True).sort_values(['mjd','id']).reset_index(drop=True)
    assert z.id.is_unique
    return z,d
