"""One-day linear shrinkage of matched past directions. No flexible features."""
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import DAY,HOUR,Track,series,displacement,unit,dot
from design import features
from external import records
from daily_fetch import zen
from inference import results,collapse
from evaluate import KEYS

def ducks():
    if zen.md5(zen.file('ducks'))!=zen.FILES['ducks'][2]:
        raise ValueError('Wrong archive')
    d=pd.read_csv(zen.file('ducks'),low_memory=False)
    d['timestamp']=pd.to_datetime(d.timestamp,format='mixed',utc=True,errors='coerce')
    d=d.dropna(subset=['timestamp','location.long','location.lat','individual.id','individual.taxon.canonical.name'])
    for idx,((species,study,animal),part) in enumerate(d.groupby(['individual.taxon.canonical.name','study.id','individual.id'])):
        if species.split()[-1].lower() in ['penelope','platyrhynchos']:
            continue
        df=part.sort_values('timestamp').drop_duplicates('timestamp')
        if len(df)<90:
            continue
        meta=dict(id=species+'_'+str(study),species=species,cluster=species,group='duck')
        x=np.deg2rad(df[['location.long','location.lat']].to_numpy())
        t=df.timestamp.dt.as_unit('us').astype('int64').values/1e6
        yield Track(meta,idx,t,x)

def earlier(tr,times,dt,offset=0):
    t,x=tr.time,tr.xy
    s=times[:,None]-np.arange(1,8)*DAY+offset*HOUR
    a,b=tr.nearest(s),tr.nearest(s+dt)
    ok=(abs(t[a]-s)<=.2*dt)&(abs(t[b]-s-dt)<=.2*dt)&(abs(t[b]-t[a]-dt)<=.2*dt)
    assert np.all(t[b][ok]<np.broadcast_to(times[:,None],s.shape)[ok])
    h=np.where(ok,unit(displacement(x[a],x[b])),0j)
    return h.sum(axis=1),(abs(h)>0).sum(axis=1)

def prefix(tr,dt):
    t,x=tr.time,tr.xy
    i=np.arange(len(t)//3)
    j=tr.nearest(t[i]+dt)
    valid=(abs(t[j]-t[i]-dt)<=.2*dt)&(j<len(i))
    a,b=i[valid],j[valid]
    y=unit(displacement(x[a],x[b]))
    S,n=earlier(tr,t[a],dt)
    return float(dot(y,S).sum()),int(n[abs(y)>0].sum())

def estimate(S,n,rho):
    den=1+(n-1)*rho
    return np.divide(rho*S,den,out=np.zeros_like(S),where=den>0)

def one(tr,common,split):
    step=tr.cadence()
    if not .8<=step/HOUR<=(2.2 if split=='ducks' else 1.2):
        return
    d=features(tr,gap=DAY/step)
    if d is None:
        return
    row={col:d[col].iloc[0] for col in KEYS}
    if split=='carnivores':
        row.update(study=tr.meta['species'],cluster=' '.join(tr.meta['species'].split()[:2]))
    starts=tr.time[d.i.to_numpy()]
    y=d.y.values
    S,n=earlier(tr,starts,step)
    row.update(scenario='main',n=len(y),hours=step/HOUR,coverage=np.mean(n>0),pairs=int(n.sum()))
    if common is None:
        if n[abs(y)>0].sum()==0:
            return
        return dict(**row,rho=dot(S,y).sum()/n[abs(y)>0].sum())
    mass,count=prefix(tr,step)
    track=np.clip(mass/count,0,1) if count>=20 else common
    shrunk=np.clip((mass+50*common)/(count+50),0,1)
    row.update(common_rate=common,individual_rate=track,shrunk_rate=shrunk,prefix_pairs=count)
    for key,rho in [('zero',0.),('raw',1.),('common',common),('individual',track),('shrunk',shrunk)]:
        row[key]=np.mean(abs(estimate(S,n,rho)-y)**2)
    shifted=[earlier(tr,starts,step,k) for k in (-6,6)]
    row['shifted']=np.mean([np.mean(abs(estimate(v,l,shrunk)-y)**2) for v,l in shifted])
    return row

def process(split,common):
    if split=='ducks':
        source=ducks()
    elif split=='carnivores':
        source=records(split)
    else:
        source=series(split)
    rows=[]
    for tr in source:
        item=one(tr,common,split)
        if item is not None:
            rows.append(item)
    d=pd.DataFrame(rows)
    if common is None:
        return float(np.clip(collapse(d,['rho']).rho.mean(),0,1))
    if d.empty:
        print(split,'No eligible tracks')
        return
    pairs=[('common','zero'),('individual','zero'),('shrunk','zero'),('shrunk','common'),
           ('shrunk','raw'),('shrunk','shifted')]
    if split!='ducks':
        q=pd.read_csv('results/'+split+'_tomorrow.csv')
        idx=KEYS+['n']
        d=d.merge(q[idx+['space','past','difference']],on=idx,validate='one_to_one',how='inner')
        assert len(d)==len(q)==len(rows)
        pairs.extend([('shrunk','difference'),('shrunk','past'),('shrunk','space')])
    else:
        match=d[d.hours<=1.2].copy()
        match['scenario']='hour'
        d=pd.concat([d,match],ignore_index=True)
    d.to_csv(f'results/{split}_shrinkage.csv',index=False,float_format='%.10g')
    summary=results(d,pairs)
    summary.to_csv(f'results/{split}_shrinkage_stats.csv',index=False,float_format='%.10g')
    print(split,len(rows),summary[['scenario','model','reference','gain','lo','hi','win','clusters']].round(6).to_string(index=False),flush=True)

if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    rate=process('dev',None)
    print('Development alignment',rate,flush=True)
    for part in ('test','reserve','carnivores','ducks'):
        process(part,rate)
