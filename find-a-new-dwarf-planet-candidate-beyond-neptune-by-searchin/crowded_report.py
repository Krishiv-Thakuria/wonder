"""Reconcile ordered paths, extra nights and near-trajectory comparisons."""
from pathlib import Path
import argparse,json,hashlib
import pandas as pd,numpy as np
from dense_validation import out,dest

def ident(r):
    return hashlib.sha256(r.key.encode()).hexdigest()[:14]


def summary(band,live,blocks=None,keys=None):
    if live:
        a=pd.read_csv(out/'audited.csv')
        a=a[a.band==band].copy()
        # A later block can rediscover the same set and win the
        # global ranking by a tiny difference in the held-night error.
        if keys is not None:a=a[a.key.isin(keys)].copy()
        elif blocks is not None:a=a[a.block.isin(blocks)].copy()
        a['path']=[ident(r) for r in a.itertuples()]
        rows=[]
        for r in a.itertuples():
            p=out/'predictions'/(r.path+'.csv.gz')
            if r.fast:continue
            if not p.exists():raise FileNotFoundError(p)
            d=pd.read_csv(p)
            items=dict(path=r.path,tests=d.expnum.nunique())
            for i in range(9):items['count'+str(i)]=int(sum(d.control==i))
            hits=d[d.control==0].sort_values('sepMatch')
            items['matches']=' '.join(hits.id)
            items['minsep']=hits.sepMatch.min()
            rows.append(items)
        a=a.merge(pd.DataFrame(rows),on='path',how='left')
        a.to_csv(out/(band+'-audit.csv'),index=False)
    else:a=pd.read_csv('measurements/crowded-'+band+'.csv')
    assert a.key.is_unique
    assert (a.hold<1).all()
    assert all(r.path==ident(r) for r in a.itertuples())
    print(band,'distinct',len(a),'fast',sum(a.fast>0),'known',sum(a.catalogMax<1))
    for label,b in [('all',a),('known',a[a.catalogMax<1]),('unidentified',a[~(a.catalogMax<1)])]:
        n=b[['count'+str(i) for i in range(9)]].sum().to_numpy(dtype=int)
        print(label,'tested',b.tests.notna().sum(),'predictions',int(b.tests.sum()),'matches',n.tolist(),
              'control mean',n[1:].mean(),'distinct central matches',len(set(' '.join(b.matches.dropna()).split())))
    print('strongest',a.sort_values('hold')[['path','hold','rms','r','H','count0','n']].head(5).round(4).to_string(index=False))


def metrics(band):
    s=json.loads((dest/(band+'.json')).read_text())
    print(band,'sources',s['kept'],'counts',s['counts'])
    p=dest/(band+'.csv')
    if band=='gri':
        a=p.read_bytes()
        n=3436544
        print('first bytes',n,hashlib.sha256(a[:n]).hexdigest(),'whole',hashlib.sha256(a).hexdigest())
        if p.with_suffix('.prior').exists():
            old=p.with_suffix('.prior').read_bytes()
            print('previous file identical through byte',len(old),a.startswith(old))
        d=pd.read_csv(dest/'gri-sources.csv.gz',usecols=['mjd'])
        indices=pd.read_csv(p,usecols=['i']).i.to_numpy()
        print('prefix',sum(d.mjd.values[indices]<d.mjd.iloc[100000]))
    table=pd.read_csv(dest/(band+'-result.csv'))
    print('profile pass',len(table),'extra nights',sum(table.extra>0))
    a=pd.concat([pd.read_csv(f) for f in (out/band).glob('block-*.csv')],ignore_index=True)
    print('trial sets',len(a),'sent to full fit',sum(a.held2<1.15),'passing',sum(a.hold<1))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--band',default='gri',choices=['gri','z'])
    a=p.parse_args()
    if a.live:metrics(a.band)
    summary(a.band,a.live)
