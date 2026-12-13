"""How far forward does the signal travel? Secondary, direct horizon fits.

Use the same eligible main forecast origins, and score the observed step
beginning h nominal intervals after the origin. For h>0 the outcome does
not share any fixes with the prediction. No intermediate updates are used.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import displacement,unit,clip,series,HOUR
from design import features
from predictors import variables,BASE,CENTERS,FIELD,CLOCK
from inference import results

HORIZONS=np.arange(49)
# Re-use the filtered one-step HMM forecast as one scalar direction feature.
NAMES=BASE+CENTERS+['hmm']+FIELD+CLOCK
SPECS={'local':BASE,'field':BASE+FIELD,'strong':BASE+CENTERS+['hmm'],
       'stack':BASE+CENTERS+['hmm']+FIELD,'all':NAMES}
J={name:np.array([NAMES.index(k) for k in keys]) for name,keys in SPECS.items()}

def observations(tr):
    d=features(tr,hmm=True,extra=True)
    if d is None:
        return
    x=variables(d)
    design=np.column_stack([x[k] for k in NAMES])
    i=d.i.to_numpy()
    t=tr.time
    dt=d.dt.iloc[0]*HOUR
    # Compute nearest observations in chunks for long tracks.
    for h in HORIZONS:
        a=t[i]+h*dt
        j,k=tr.nearest(a),tr.nearest(a+dt)
        keep=(abs(t[j]-a)<=.2*dt)&(abs(t[k]-a-dt)<=.2*dt)&(abs(t[k]-t[j]-dt)<=.2*dt)
        if keep.sum()<30:
            continue
        y=unit(displacement(tr.xy[j[keep]],tr.xy[k[keep]]))
        if h==0:
            assert np.allclose(y,d.y.to_numpy())
        else:
            assert np.all(j[keep]>i[keep])
        yield h, design[keep],y

def train():
    # Equal origin, animal, table and cluster weights at each horizon.
    entries={h:{} for h in HORIZONS}
    for tr in series('dev'):
        for h,x,y in observations(tr):
            full=np.column_stack([x,y])
            gram=(full.conj().T@full).real/len(full)
            key=tr.meta
            entries[h].setdefault(key['cluster'],{}).setdefault(key['id'],[]).append(gram)
    models={}
    coef=[]
    for h,group in entries.items():
        G=np.mean([np.mean([np.mean(g,axis=0) for g in tab.values()],axis=0)
                   for tab in group.values()],axis=0)
        for name,ix in J.items():
            beta=np.linalg.solve(G[np.ix_(ix,ix)]+.0001*np.eye(len(ix)),G[ix,-1])
            models[h,name]=beta
            coef.append(dict(h=h,model=name,**dict(zip(SPECS[name],beta))))
    # Verify the h=0 fits really are the locked models.
    primary=json.loads(Path('coefficients.json').read_text())
    for name,keys in SPECS.items():
        np.testing.assert_allclose(models[0,name],[primary[name][k] for k in keys],atol=1.e-6)
    pd.DataFrame(coef).to_csv('results/horizon_fits.csv',index=False,float_format='%.10g')
    print('Fitted development response curves and checked lag zero',flush=True)
    return models

def evaluate(split,models):
    rows=[]
    names=list(SPECS)
    def weights(h):
        b=np.zeros((len(NAMES),len(names)))
        for j,name in enumerate(names):
            b[J[name],j]=models[h,name]
        return b
    matrices=[weights(h) for h in HORIZONS]
    for tr in series(split):
        for h,x,y in observations(tr):
            pred=clip(x@matrices[h])
            err=np.mean(abs(pred-y[:,None])**2,axis=0)
            rows.append(dict(scenario=h,study=tr.meta['id'],cluster=tr.meta['cluster'],animal=tr.animal,
                             species=tr.meta['species'],n=len(y),**dict(zip(names,err))))
    df=pd.DataFrame(rows)
    comps=results(df,[('field','local'),('stack','strong'),('all','stack')])
    comps.to_csv(f'results/{split}_horizon_stats.csv',index=False,float_format='%.10g')
    # Save cluster-level gain curves for reanalysis without raw locations.
    a=df.groupby(['scenario','cluster','study'])[names].mean().groupby(['scenario','cluster']).mean()
    a.to_csv(f'results/{split}_horizon_losses.csv',float_format='%.10g')
    print(split,comps[(comps.scenario.isin([0,1,2,6,12,23,24,47]))&
                     (comps.model=='stack')][['scenario','gain','lo','hi','win','clusters']].round(6),flush=True)

if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    model=train()
    for part in ['test','reserve']:
        evaluate(part,model)
