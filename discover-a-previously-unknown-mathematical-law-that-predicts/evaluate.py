"""Apply the locked forecast rules, storing only loss summaries per track."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from design import features,series,unit
from predictors import predict

OUT=Path('results')
KEYS=['cluster','study','species','category','animal']

def summarize(d,pred,condition,mask=None):
    if mask is None:
        mask=np.ones(len(d),bool)
    if not mask.any():
        return None
    losses={key:abs(np.asarray(value)-d.y.values)**2 for key,value in pred.items()}
    row={c:d[c].iloc[0] for c in KEYS}
    row.update(scenario=condition,n=int(mask.sum()),hours=d.dt.iloc[0])
    row.update({key:loss[mask].mean() for key,loss in losses.items()})
    return row

def run(split,scenario):
    models=json.loads(Path('coefficients.json').read_text())
    stride=2 if scenario=='double' else 1
    gap=int(scenario=='gap')
    primary=scenario=='main'
    records=[]
    count=0
    for tr in series(split):
        d=features(tr,stride=stride,gap=gap,hmm=True,extra=primary)
        if d is None:
            continue
        p=predict(d,models,clock=primary,gap=gap)
        records.append(summarize(d,p,scenario))
        count+=1
        if primary:
            records.append(summarize(d,p,'long',(d.small.values>100)&(d.nextstep.values>100)))
            records.append(summarize(d,p,'past100',d.small.values>100))
            records.append(summarize(d,p,'hour',np.full(len(d),.8<=d.dt.iloc[0]<=1.2)))
        if count%50==0:
            print(split,scenario,count,'tracks',flush=True)
    frame=pd.DataFrame([r for r in records if r])
    OUT.mkdir(exist_ok=True)
    frame.to_csv(OUT/f'{split}_{scenario}.csv',index=False,float_format='%.10g')
    print(frame.groupby('scenario').n.agg(['size','sum']),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('split',choices=['dev','test','reserve'])
    p.add_argument('scenario',nargs='+',choices=['main','double','gap'])
    ns=p.parse_args()
    for which in ns.scenario:
        run(ns.split,which)
