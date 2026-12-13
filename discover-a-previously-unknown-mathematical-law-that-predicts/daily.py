"""Test a daily difference of bearings vs direct past headings and shifted times."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import series,displacement,unit,clip,HOUR,DAY
from design import features,weights,matrix_fit
from predictors import predict
from evaluate import KEYS
from inference import results

OFFSETS=list(range(-8,9))
PLACEBO=[-8,-6,-4,4,6,8]

def clock_terms(tr,d,offsets):
    t,x=tr.time,tr.xy
    i=d.i.values
    step=d.dt.iloc[0]*HOUR
    ref=t[i,None]-np.arange(1,8)*DAY
    need=sorted(set(j+r for j in offsets for r in [-1,0,1,2]))
    k,b,valid={},{},{}
    for j in need:
        aim=ref+j*step
        k[j]=tr.nearest(aim)
        valid[j]=(abs(t[k[j]]-aim)<=.55*step)&(k[j]<i[:,None])
        b[j]=unit(displacement(x[i,None],x[k[j]]))
    pairs={}
    heading=[]
    coverage={}
    for j in offsets:
        cols=[]
        masks=[]
        for a,z in [(j,j+1),(j-1,j+2)]:
            ok=valid[a]&valid[z]&(k[a]<k[z])
            masks.append(ok.mean(axis=1))
            cols.append(((b[z]-b[a])*ok).mean(axis=1))
            if j==0:
                v=unit(displacement(x[k[a]],x[k[z]]))
                heading.append((v*ok).mean(axis=1))
        pairs[j]=np.column_stack(cols)
        coverage[j]=np.mean(masks,axis=0)
    return pairs,np.column_stack(heading),coverage

def data(split,offsets):
    models=json.loads(Path('coefficients.json').read_text())
    for tr in series(split):
        if not .8<=tr.cadence()/HOUR<=1.2:
            continue
        d=features(tr,hmm=True)
        if d is None:
            continue
        base=predict(d,models,clock=False)['stack']
        pairs,heading,coverage=clock_terms(tr,d,offsets)
        yield d,base,pairs,heading,coverage

def train():
    blocks=[]
    for d,base,pairs,heading,coverage in data('dev',[0]):
        meta=d[KEYS].copy()
        meta['r']=d.y.values-base
        meta[['a','b']]=pairs[0]
        meta[['c','d']]=heading
        blocks.append(meta)
    df=pd.concat(blocks,ignore_index=True)
    w=weights(df)
    return {name:matrix_fit(df[cols].values,df.r.values,w).tolist()
            for name,cols in [('bearing',['a','b']),('heading',['c','d'])]}

def evaluate(split,model):
    samples=[]
    for d,base,pairs,heading,coverage in data(split,OFFSETS):
        y=d.y.values
        row={k:d[k].iloc[0] for k in KEYS}
        row.update(scenario='hourly',n=len(d),stack=np.mean(abs(y-base)**2))
        for j in OFFSETS:
            p=clip(base+pairs[j]@model['bearing'])
            row[f'phase{j}']=np.mean(abs(y-p)**2)
            row[f'coverage{j}']=coverage[j].mean()
        row['placebo']=np.mean([row[f'phase{j}'] for j in PLACEBO])
        row['heading']=np.mean(abs(y-clip(base+heading@model['heading']))**2)
        samples.append(row)
    df=pd.DataFrame(samples)
    df.to_csv(f'results/{split}_daily.csv',index=False,float_format='%.10g')
    pairs=[('phase0','stack'),('phase0','heading'),('phase0','placebo')]
    pairs+=[(f'phase{j}','stack') for j in OFFSETS if j!=0]
    stats=results(df,pairs)
    stats.to_csv(f'results/{split}_daily_stats.csv',index=False,float_format='%.10g')
    print(split,stats[['model','reference','gain','lo','hi','win','clusters']].head(3).round(6),flush=True)

if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    coef=train()
    print(coef,flush=True)
    Path('results/daily_coefficients.json').write_text(json.dumps(coef,indent=2)+'\n')
    for part in ['test','reserve']:
        evaluate(part,coef)
