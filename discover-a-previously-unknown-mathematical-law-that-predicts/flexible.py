"""Can the return field improve a nonlinear model with other spatial predictors?

Use four group folds of development to choose iteration count. Train on
development, score unchanged test and reserve episodes. Local coordinates are
relative to the latest heading, with a fallback to earlier recorded headings.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import gc
import json
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold
from design import features,series,weights,unit,clip
from predictors import variables,bearings
from evaluate import KEYS
from inference import results

VARIANTS=('nonlinear','plus_field','plus_clock','full_history')
STAGES=(40,100,200)

def assemble(tr):
    d=features(tr,hmm=True,extra=True)
    if d is None:
        return
    basis=d.u.to_numpy().copy()
    for col in ('v','w'):
        basis=np.where(abs(basis)>0,basis,d[col].values)
    basis=np.where(abs(basis)>0,basis,1+0j)
    # Relative solar time at the forecast origin, not the target.
    i=d.i.to_numpy()
    phase=2*np.pi*(tr.time[i]%86400)/86400+tr.xy[i,0]
    x=variables(d)
    s=d.scale.to_numpy()
    out={k:d[k].values for k in ['crw','z','zp','b','c','straight','dt']}
    out['solar_sin']=np.sin(phase)
    out['solar_cos']=np.cos(phase)
    out['ratio']=d.small.to_numpy()/s
    out['log_scale']=np.log(s)
    def add(key,vec):
        q=vec*basis.conj()
        out[key+'_p']=q.real
        out[key+'_t']=q.imag
    for key in ('u','v','w','hmm'):
        add(key,d[key].values)
    for key in ('home','home8','home32','home128'):
        r=d[key].values
        out[key+'_dist']=abs(r)/s
        add(key,unit(r))
    add('field',x['return_field'])
    for k in ['short','wide']:
        add('clock_'+k,x[k])
    for j,r in enumerate(bearings(d).T):
        add('lag'+str(j),unit(r))
        out['lag'+str(j)+'_ratio']=abs(r)/s
    target=d.y.values*basis.conj()
    ret=pd.DataFrame({key:np.asarray(val,dtype=np.float32) for key,val in out.items()})
    for key in KEYS:
        ret[key]=str(d[key].iloc[0])
    ret['y']=target
    return ret

def table(split):
    parts=[]
    for tr in series(split):
        d=assemble(tr)
        if d is not None:
            parts.append(d)
    t=pd.concat(parts,ignore_index=True)
    print(split,len(t),flush=True)
    return t

def inputs(d,v):
    excl={'nonlinear':('lag','clock_','field_'),'plus_field':('lag','clock_'),
          'plus_clock':('lag',),'full_history':()}[v]
    return d[[k for k in d if k not in KEYS+['y'] and not k.startswith(excl)]].to_numpy(np.float32)

def train(x,y,w,n):
    model=HistGradientBoostingRegressor(max_iter=n,max_leaf_nodes=15,min_samples_leaf=250,
          learning_rate=.06,l2_regularization=5,early_stopping=False,random_state=182)
    return model.fit(x,y,sample_weight=w*len(w)/w.sum())

def develop(d):
    y=d.y.values
    w=weights(d)
    folds=GroupKFold(n_splits=4,shuffle=True,random_state=373)
    fitted={}
    rows=[]
    for variant in VARIANTS:
        x=inputs(d,variant)
        losses=np.zeros(len(STAGES))
        for it,(a,b) in enumerate(folds.split(x,groups=d.cluster)):
            preds=np.zeros((len(STAGES),len(b)),dtype=complex)
            for facet,mult in [(y.real,1.),(y.imag,1j)]:
                model=train(x[a],facet[a],w[a],max(STAGES))
                for n,v in enumerate(model.staged_predict(x[b]),1):
                    if n in STAGES:
                        preds[STAGES.index(n)]+=mult*v
            errors=abs(clip(preds)-y[b])**2
            losses+=errors@w[b]
            print(variant,'fold',it+1,'complete',flush=True)
        n=STAGES[np.argmin(losses)]
        for stage,loss in zip(STAGES,losses):
            rows.append(dict(variant=variant,iterations=stage,mse=loss,chosen=stage==n))
        print(variant,'CV',losses,'chosen',n,flush=True)
        fitted[variant]=[train(x,target,w,n) for target in (y.real,y.imag)]
    pd.DataFrame(rows).to_csv('results/nonlinear_cv.csv',index=False)
    return fitted

def evaluate(fitted,d,split):
    scores=d[KEYS].copy()
    for v,(a,b) in fitted.items():
        x=inputs(d,v)
        out=clip(a.predict(x)+1j*b.predict(x))
        scores[v]=abs(d.y.values-out)**2
    agg=scores.groupby(KEYS)
    m=agg[list(VARIANTS)].mean().reset_index()
    m['n']=agg.size().values
    m['scenario']='main'
    primary=pd.read_csv('results/'+split+'_main.csv',dtype={'animal':str})
    primary=primary[primary.scenario=='main'][KEYS+['n','field','stack','all','strong']]
    m=m.merge(primary,on=KEYS+['n'],how='inner',validate='one_to_one')
    assert len(m)==len(primary) and m.n.sum()==len(d)
    m.to_csv(f'results/{split}_flexible.csv',index=False,float_format='%.10g')
    comparisons=[('plus_field','nonlinear'),('plus_clock','plus_field'),
                 ('full_history','plus_clock'),('nonlinear','strong'),
                 ('field','nonlinear'),('all','full_history')]
    r=results(m,comparisons)
    r.to_csv(f'results/{split}_flexible_comparisons.csv',index=False)
    print(split,r[['model','reference','gain','lo','hi','win','sign_p']].round(6),flush=True)

if __name__=='__main__':
    import time
    Path('results').mkdir(exist_ok=True)
    fitted=develop(table('dev'))
    gc.collect()
    for split in ('test','reserve'):
        for _ in range(180):
            if Path(f'results/{split}_main.csv').is_file():
                break
            time.sleep(10)
        evaluate(fitted,table(split),split)
        gc.collect()
