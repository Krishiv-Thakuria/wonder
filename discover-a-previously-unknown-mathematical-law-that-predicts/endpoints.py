"""Compare shifting the near and far ends of forecast displacements.

Hold all predictions, origins and candidate fixes fixed across comparisons.
Predict an s-interval displacement. Score its direction, then separately
delay the start, the end, or both by a single native sampling interval.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import unit,displacement,series
from design import features
from predictors import predict
from inference import results

STRIDES=(2,4,8,12,24,48)
ENDS={'immediate':(0,2),'near':(1,2),'far':(0,3),'both':(1,3)}
PAIRS=[(f'{end}_{a}',f'{end}_{b}') for a,b in [('stack','strong'),('field','local')] for end in ENDS]
PAIRS.extend([('penalty_near','penalty_far'),('penalty_both','penalty_far')])

def matched(tr,stride,model):
    d=features(tr,stride=stride,hmm=True)
    if d is None:
        return
    i=d.i.to_numpy()
    dt=tr.cadence()
    target=tr.time[i,None]+dt*np.array([0,1,stride,stride+1])
    k=tr.nearest(target)
    good=np.max(abs(tr.time[k]-target),axis=1)<=.2*dt
    if good.sum()<30:
        return
    d=d.loc[good]
    k=k[good]
    assert np.all(k[:,0]==d.i.values) and np.all(np.diff(k,axis=1)>0)
    p=predict(d,model,clock=False)
    row=dict(study=tr.meta['id'],cluster=tr.meta['cluster'],species=tr.meta['species'],animal=tr.animal,
             n=len(d),scenario=stride,hours=stride*dt/3600)
    for label,(a,b) in ENDS.items():
        y=unit(displacement(tr.xy[k[:,a]],tr.xy[k[:,b]]))
        if label=='immediate':
            assert np.max(abs(d.y.values-y))<1e-7
        for name in ('strong','stack','field','local'):
            row[f'{label}_{name}']=np.mean(abs(y-p[name])**2)
        row['penalty_'+label]=row[label+'_stack']-row[label+'_strong']
    return row

def run(split,iterator):
    model=json.loads(Path('coefficients.json').read_text())
    rows=[]
    for j,tr in enumerate(iterator):
        for stride in STRIDES:
            r=matched(tr,stride,model)
            if r is not None:
                rows.append(r)
        if j%25==0:
            print(split,j,len(rows),flush=True)
    df=pd.DataFrame(rows)
    out=Path('results')
    out.mkdir(exist_ok=True)
    if df.empty:
        print('No matches',split)
        return
    df.to_csv(out/f'{split}_endpoints.csv',index=False,float_format='%.10g')
    summary=results(df,PAIRS)
    summary.to_csv(out/f'{split}_endpoint_stats.csv',index=False,float_format='%.10g')
    print(summary[summary.model.str.contains('stack')].pivot(index='scenario',columns='model',values='gain').round(5),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('splits',nargs='+',choices=['test','reserve','cattle','gulls','raptors','buffalo'])
    for key in p.parse_args().splits:
        if key in ['test','reserve']:
            run(key,series(key))
        else:
            from external import records
            run(key,records(key))
