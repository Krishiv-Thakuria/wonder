"""Compare nested feature sets with a 24-hour gap before the scored heading."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from flexible import train,STAGES
from design import features,weights
from tracks import HOUR,DAY,series,clip,unit
from states import predict as state_forecast
from predictors import kernel
from recency import dense,BAG
from daily import clock_terms
from external import records
from evaluate import KEYS
from inference import results

MODELS=['space','past','difference']

def assemble(tr):
    step=tr.cadence()
    if not .8<=step/HOUR<=1.2:
        return
    # Convert 24 elapsed hours to a (possibly fractional) number of steps.
    d=features(tr,gap=DAY/step,hmm=False)
    if d is None:
        return
    i=d.i.values
    future=tr.nearest(tr.time[i]+DAY)
    assert np.min(tr.time[future]-tr.time[i])>23*HOUR
    assert np.max(abs(tr.time[future]-tr.time[i]-DAY))<=.20*step
    basis=d.u.to_numpy().copy()
    for k in ['v','w']:
        basis=np.where(abs(basis)>0,basis,d[k].values)
    basis=np.where(abs(basis)>0,basis,1+0j)
    out={key:d[key].values for key in ['crw','z','zp','c','b','straight','dt']}
    def vector(name,x):
        z=x*basis.conj()
        out[name+'_p']=z.real
        out[name+'_t']=z.imag
    for k in ['u','v','w']:
        vector(k,d[k].values)
    phase=(tr.time[i]%DAY)*2*np.pi/DAY+tr.xy[i,0]
    out['solar_sin']=np.sin(phase)
    out['solar_cos']=np.cos(phase)
    out['scale']=np.log(d.scale.values)
    vector('state',state_forecast(tr,step,.2,d.scale.iloc[0],i,0))
    for k in ['home','home8','home32','home128']:
        r=d[k].values
        vector(k,unit(r))
        out[k+'_r']=abs(r)/d.scale.values
    vector('return',(1-d.crw.values)**2*kernel(d))
    cloud=dense(tr,d)
    for k in BAG:
        vector(k,cloud[k].values)
    pairs,headings,coverage=clock_terms(tr,d,[0])
    for j in range(2):
        vector('past'+str(j),headings[:,j])
        vector('diff'+str(j),pairs[0][:,j])
    out['past_coverage']=coverage[0]
    result=pd.DataFrame({k:v.astype('float32') for k,v in out.items()})
    for col in KEYS:
        result[col]=d[col].iloc[0]
    result['y']=d.y.values*basis.conj()
    return result

def table(split):
    blocks=[]
    source=records(split) if split=='carnivores' else series(split)
    for tr in source:
        part=assemble(tr)
        if part is not None:
            if split=='carnivores':
                binomial=' '.join(tr.meta['species'].split()[:2])
                part['study']=tr.meta['species']
                part['cluster']=binomial
            blocks.append(part)
    z=pd.concat(blocks,ignore_index=True)
    print(split,len(z),len(blocks),z.cluster.nunique(),flush=True)
    return z

def inputs(d,name):
    exclude={'space':('past','diff'),'past':('diff',),'difference':()}[name]
    keys=[k for k in d if k not in KEYS+['y'] and not k.startswith(exclude)]
    return d[keys].to_numpy(np.float32)

def develop(d):
    y=d.y.values
    w=weights(d)
    folds=GroupKFold(n_splits=4,shuffle=True,random_state=373)
    models={}
    rows=[]
    for name in MODELS:
        x=inputs(d,name)
        risk=np.zeros(len(STAGES))
        for it,(a,b) in enumerate(folds.split(x,groups=d.cluster)):
            pred=np.zeros((len(STAGES),len(b)),complex)
            for label,m in [(y.real,1.),(y.imag,1j)]:
                fit=train(x[a],label[a],w[a],max(STAGES))
                for stage,v in enumerate(fit.staged_predict(x[b]),1):
                    if stage in STAGES:
                        pred[STAGES.index(stage)]+=m*v
            risk+=abs(y[b]-clip(pred))**2@w[b]
            print(name,'fold',it+1,flush=True)
        n=STAGES[np.argmin(risk)]
        rows.extend(dict(model=name,n=k,risk=r,selected=n==k) for k,r in zip(STAGES,risk))
        models[name]=[train(x,t,w,n) for t in [y.real,y.imag]]
    pd.DataFrame(rows).to_csv('results/tomorrow_cv.csv',index=False)
    return models

def report(split,agg):
    if len(agg)==0:
        print('Empty subset',split)
        return
    pairs=[('past','space'),('difference','past'),('difference','space'),('space','zero'),('past','zero'),('difference','zero')]
    stats=results(agg,pairs)
    stats.to_csv(f'results/{split}_tomorrow_stats.csv',index=False,float_format='%.10g')
    print(split,stats[['model','reference','clusters','gain','lo','hi','win']].round(6),flush=True)

def score(split,d,models):
    df=d[KEYS].copy()
    df['zero']=abs(d.y.values)**2
    for name,(a,b) in models.items():
        x=inputs(d,name)
        df[name]=abs(d.y.values-clip(a.predict(x)+1j*b.predict(x)))**2
    grouped=df.groupby(KEYS)
    agg=grouped[MODELS+['zero']].mean().reset_index()
    agg['n']=grouped.size().values
    agg['scenario']='24hours'
    agg.to_csv(f'results/{split}_tomorrow.csv',index=False,float_format='%.10g')
    report(split,agg)
    if split=='carnivores':
        seen={' '.join(s.split()[:2]).lower() for s in pd.read_csv('studies.csv').species.unique()}
        report('other_taxa',agg[~agg.cluster.str.lower().isin(seen)])

if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    models=develop(table('dev'))
    for split in ('test','reserve','carnivores'):
        score(split,table(split),models)
