"""Account for dropped or unobserved fields separately at each search stage."""
import argparse,json,gzip
from collections import Counter
import pandas as pd
import numpy as np
from fink_archive import ROOT,cones,path
from fink_search import output
def counts(stop):
    totals=Counter()
    status=Counter()
    audits=[]
    skipped=[]
    for j,center in enumerate(cones()[:stop]):
        seen=False
        for radius in (4320,2700,1800):
            p=path(*center,radius)
            base=output(j,radius)
            if not p.exists():continue
            seen=True
            totals['downloads']+=1
            with gzip.open(p) as f:n=len(json.load(f))
            totals['empty']+=n==0
            totals['records']+=n
            if not (base/'stats.json').exists():
                skipped.append((j,'stats'));continue
            c=json.loads((base/'stats.json').read_text())
            totals['nonempty']+=c['alerts']>0
            totals['multi']+=c['nights']>1
            for k in ('alerts','endpoints','eligible','triples'):totals[k]+=c[k]
            if (base/'profiles.csv').exists():
                t=pd.read_csv(base/'profiles.csv')
                totals['arcs']+=len(t)
                if len(t):
                    totals['supported']+=int((t.n_extra>0).sum())
                    totals['bright']+=int((t.H<6.5).sum())
            else:skipped.append((j,'orbits'))
            if c['nights']<2:continue
            if not (base/'verified.json').exists():
                skipped.append((j,'verified'));continue
            v=json.loads((base/'verified.json').read_text())
            for k in ('pairs','tests','seeds','selected','support','fit','keep'):totals[k]+=v[k]
            if not v['keep']:continue
            if not (base/'audit.csv').exists():
                skipped.append((j,'audit'));continue
            d=pd.read_csv(base/'audit.csv')
            status.update(d.status)
            d=d[d.status=='fit'].copy()
            if not len(d):continue
            d['cone']=base.name
            audits.append(d)
        if not seen:skipped.append((j,'no response'))
    print('totals',dict(totals))
    print('status',dict(status))
    print('missing',skipped)
    if audits:
        q=pd.concat(audits,ignore_index=True)
        print('passed by older visit',q.old.value_counts().to_dict())
        q.to_csv(ROOT/'passed.csv',index=False)
        print(q[q.gap>140][['cone','seed','old','other','id1','id2','gap','H','joint','held']].round(4).to_string(index=False))
    return totals,status
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=len(cones()))
    counts(p.parse_args().stop)
