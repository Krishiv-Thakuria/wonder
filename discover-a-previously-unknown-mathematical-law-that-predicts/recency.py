"""Separate access to old locations from knowledge of their ages.

Secondary ablations: average over all 8! assignments of radii to anchors
in closed form, then compare dense kernels fitted on the development set.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import series,unit,clip,displacement,HOUR
from design import features,weights,matrix_fit,LAGS
from predictors import variables,BASE,CENTERS,bearings
from evaluate import KEYS
from inference import results

STRONG=BASE+CENTERS+['hmm']
BAG=['density1','density4','density16','density64','densityInf']
ADD={
    'baseline':[], 'sparse':['return_field'],'shuffled':['exchangeable'],
    'bag':BAG,'bag_sparse':BAG+['return_field'],
    'dense':['harmonic'],'dense_flat':['flat'],'dense_fixed':['harmonic_fixed'],
    'bag_dense':BAG+['harmonic'],'bag_dense_sparse':BAG+['harmonic','return_field'],
    'fitted_time':BAG+['harmonic','flat','power05','power15','power2','return_field'],
}
PAIRS=[('sparse','shuffled'),('sparse','bag'),('bag','baseline'),('bag_sparse','bag'),
       ('dense','sparse'),('dense','dense_flat'),('dense','dense_fixed'),
       ('bag_dense','bag'),('bag_dense_sparse','bag_dense'),('fitted_time','bag_dense_sparse')]

def unordered(d):
    r=bearings(d)
    distance=abs(r)/d.scale.values[:,None]
    avg=np.mean([1/(1+distance/np.sqrt(k)) for k in LAGS],axis=0)
    return np.mean(unit(r)*avg,axis=1)*(1-d.crw.values)**2

def dense(tr,d):
    """Identical 255-slot history for each dense alternative. A slot with
    no fix within 0.45 nominal steps is dropped. Divide by available weight.
    Keep repeated positions (which have a zero vector) in the denominator.
    """
    t,x=tr.time,tr.xy
    dt=d.dt.iloc[0]*HOUR
    lag=np.arange(2.,257.)
    exponent=np.array([0.,.5,1.,1.5,2.])
    w=lag[:,None]**(-exponent)
    blocks=[]
    for start in range(0,len(d),512):
        z=d.iloc[start:start+512]
        i=z.i.values
        target=t[i,None]-dt*lag
        j=tr.nearest(target)
        valid=abs(t[j]-target)<=.45*dt
        delta=displacement(x[i,None],x[j])
        u=unit(delta)*valid
        dist=abs(delta)/z.scale.values[:,None]
        coeff=(1-z.crw.values)**2
        denom=(valid@w).clip(min=1.e-10)
        out={}
        for name,radius in zip(BAG,[1,4,16,64,np.inf]):
            F=u/(1+dist/radius)
            out[name]=coeff*F.sum(axis=1)/denom[:,0]
            if radius==4:
                out['harmonic_fixed']=coeff*(F@w[:,2])/denom[:,2]
        F=u/(1+dist/np.sqrt(lag))
        values=coeff[:,None]*(F@w)/denom
        for key,v in zip(['flat','power05','harmonic','power15','power2'],values.T):
            out[key]=v
        blocks.append(pd.DataFrame(out))
    return pd.concat(blocks,ignore_index=True)

def one(tr):
    d=features(tr,hmm=True)
    if d is None:
        return
    control=variables(d,include_clock=False)
    out=d[KEYS+['y']].copy()
    for key in STRONG+['return_field']:
        out[key]=control[key]
    out['exchangeable']=unordered(d)
    return pd.concat([out,dense(tr,d)],axis=1)

def table(split):
    blocks=[]
    for tr in series(split):
        frame=one(tr)
        if frame is not None:
            blocks.append(frame)
        if len(blocks) and len(blocks)%50==0:
            print(split,len(blocks),'tracks',flush=True)
    return pd.concat(blocks,ignore_index=True)

def train(d):
    w=weights(d)
    y=d.y.values
    models={}
    for name,terms in ADD.items():
        names=STRONG+terms
        beta=matrix_fit(d[names].values,y,w)
        models[name]=dict(zip(names,beta.tolist()))
    orig=json.loads(Path('coefficients.json').read_text())
    for key,ref in [('baseline','strong'),('sparse','stack')]:
        for name,b in models[key].items():
            assert abs(b-orig[ref][name])<1.e-6
    return models

def test(split,d,models):
    df=d[KEYS].copy()
    for name,beta in models.items():
        x=d[list(beta)].values
        u=clip(x@np.array(list(beta.values())))
        df[name]=abs(u-d.y.values)**2
    parts=df.groupby(KEYS)
    m=parts[list(models)].mean().reset_index()
    m['scenario']='main'
    m['n']=parts.size().values
    m.to_csv(f'results/{split}_order.csv',index=False,float_format='%.10g')
    c=results(m,PAIRS)
    c.to_csv(f'results/{split}_order_stats.csv',index=False,float_format='%.10g')
    print(split,c[['model','reference','gain','lo','hi','win']].round(6).to_string(index=False),flush=True)

if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    m=train(table('dev'))
    Path('results/order_coefficients.json').write_text(json.dumps(m,indent=2)+'\n')
    for s in ['test','reserve']:
        test(s,table(s),m)
