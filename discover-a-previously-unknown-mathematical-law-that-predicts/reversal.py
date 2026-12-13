"""Time reversal as a descriptive check on putative directional memory.

On each exactly matched displacement in the central third, compare the gain
when predicting forward and backward. Backward predictions deliberately use
the other side of the path. They are a diagnostic, not usable forecasts.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import Track,series,windows
from design import features
from predictors import predict
from external import records
from inference import results

def direction(tr,flip,models):
    t0=tr.time
    n=len(t0)
    if flip:
        tr=Track(tr.meta,tr.animal,t0[0]+t0[-1]-t0[::-1],tr.xy[::-1])
    # Only include features from the relevant half, using prefix statistics
    # at the appropriate end of the track in either direction.
    d=features(tr,hmm=True,extra=True)
    if d is None:
        return
    h,f,anchor,dt=windows(tr)
    j=f[h[:,0]>=n//3,-1]
    assert len(j)==len(d)
    a=d.i.to_numpy()
    i,k=(n-1-j,n-1-a) if flip else (a,j)
    ok=(i>=n//3)&(k<n-n//3)
    if ok.sum()<30:
        return
    d=d.loc[ok].reset_index(drop=True)
    preds=predict(d,models)
    out=pd.DataFrame({'i':i[ok],'j':k[ok]})
    for name in ['field','local','strong','stack','all','hmm']:
        out[name]=abs(d.y.values-preds[name])**2
    return out.set_index(['i','j'])

def matched(tr,models):
    if len(tr.time)<110:
        return
    x=direction(tr,False,models)
    if x is None:
        return
    y=direction(tr,True,models)
    if y is None:
        return
    idx=x.index.intersection(y.index)
    if len(idx)<30:
        return
    item=dict(study=tr.meta['id'],cluster=tr.meta['cluster'],species=tr.meta['species'],
              animal=tr.animal,scenario='middle',n=len(idx))
    if tr.meta['id']=='carnivores':
        item['study']=item['species']
        item['cluster']=' '.join(item['species'].split()[:2])
    for label,df in [('forward',x),('reverse',y)]:
        row=df.loc[idx].mean()
        item.update({label+'_'+k:v for k,v in row.items()})
        item[label+'_spatial']=row['strong']-row['stack']
        item[label+'_memory']=row['local']-row['field']
        item[label+'_daily']=row['stack']-row['all']
    return item

def run(split,models):
    source=series(split) if split!='carnivores' else records(split)
    rows=[]
    for i,tr in enumerate(source):
        ans=matched(tr,models)
        if ans:
            rows.append(ans)
        if i%100==0:
            print(split,i,len(rows),flush=True)
    d=pd.DataFrame(rows)
    d.to_csv(f'results/{split}_reversal.csv',index=False,float_format='%.10g')
    pairs=[]
    for model,ref,suffix in [('field','local','memory'),('stack','strong','spatial'),('all','stack','daily')]:
        pairs.extend([(j+'_'+model,j+'_'+ref) for j in ('forward','reverse')])
        # compare() computes reference minus model. These columns store gains.
        pairs.append(('reverse_'+suffix,'forward_'+suffix))
    stats=results(d,pairs)
    stats.to_csv(f'results/{split}_reversal_stats.csv',index=False,float_format='%.10g')
    print(split,stats[['model','reference','gain','lo','hi','win','clusters']].round(6).to_string(index=False),flush=True)

if __name__=='__main__':
    import sys
    Path('results').mkdir(exist_ok=True)
    coef=json.loads(Path('coefficients.json').read_text())
    for part in sys.argv[1:] or ['test','reserve','carnivores']:
        run(part,coef)
