"""Rebuild the entire fourth MPC visit and test four-season gravity solutions."""
import time,argparse
import numpy as np,pandas as pd
from dad_wide import folder,wait,load
from dad_validate import rows,stations,matrices,Rapid,elements,cols
from sky import AS,vec,norm
from ztf_sparse import seasons


def augment(obs,m,ids):
    # Obs indices are positions in this run's MPC archive. Repeated temporary
    # names at different sites or on different nights are separate visits.
    targets=np.unique(obs[ids]['name'])
    keep=np.isin(obs['name'],targets,kind='sort')
    ix=np.flatnonzero(keep)
    x=obs[ix]
    known=stations()
    groups={}
    for j,i in enumerate(ix):
        if x['code'][j] in known:
            groups.setdefault((x['name'][j],x['code'][j]),[]).append(i)
    allrows={}
    for i in ids:
        ref=obs[i]
        candidates=groups.get((ref['name'],ref['code']),[])
        nearby=[int(k) for k in candidates if abs(obs['mjd'][k]-ref['mjd'])<.52]
        allrows[i]=tuple(nearby)
    ids=np.unique([n for group in allrows.values() for n in group])
    other=pd.DataFrame.from_records(obs[ids])
    other['id']=['I'+str(i) for i in ids]
    for k in ['code','name']:other[k]=other[k].str.decode('ascii').str.strip()
    u=pd.concat([m,other[m.columns]],ignore_index=True).drop_duplicates('id').reset_index(drop=True)
    return u,allrows


def run(minutes):
    if not wait(folder/'details.csv',time.monotonic()+minutes*60):return
    s,a,index,v=load()
    b=pd.read_csv(folder/'accepted.csv.gz')
    z=b.join(v,on='seed')
    d=pd.read_csv(folder/'details.csv',dtype={'name':str,'code':str})
    d=d.rename(columns={'seed':'fit'})
    m=pd.read_csv(folder/'measured.csv.gz',dtype={'name':str,'code':str})
    m,more=augment(rows(),m,d.row.unique())
    loc=dict(zip(m.id,m.index))
    mat,weights=matrices(m)
    fast=Rapid(10.,'dad4')
    seen=set()
    cases=[]
    print('positions',len(m),'coincidences',len(d),'fourth visits',len(set(more.values())),flush=True)
    for i,r in d.sort_values('sep').iterrows():
        ids=more[r.row]
        if not ids or (r.fit,ids) in seen:continue
        seen.add((r.fit,ids))
        x=z.iloc[int(r.fit)]
        source=x.ids.split()
        other=['I'+str(k) for k in ids]
        j=np.array([loc[k] for k in source+other])
        obs=mat[j]
        w=weights[j]
        seed=x[cols].values.astype(float)
        try:
            pred=norm(fast.evaluate(seed,x.epoch,obs[len(source):])[:,:,0])
            state,res=fast.fit(seed,x.epoch,obs,len(j),w)
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(state)
        rms=np.mean(res**2)**.5
        if not (rms<.50 and res.max()<1.4 and e['a']>0 and e['q']>8 and e['r']>29):continue
        t=np.r_[s.mjd.values[index[int(x.seed)]],r.mjd]
        season_count=len(np.unique(seasons(t,s.ra.iloc[int(x['first'])])))
        chi2=np.sum((res*w)**2)
        y=dict(fit=int(r.fit),seed=int(x.seed),dad=x.dad,assigned=bool(x.near or x.listed),known=x.known,
               n=len(j),m=len(ids),seasons=season_count,arc=np.ptp(t),extra=' '.join(other),name=r['name'],
               code=r.code,sep=r.sep,held=pred.max(),training=x.rms,rms=rms,worst=res.max(),chi2=chi2,
               dof=2*len(j)-6,H=x.H,epoch=x.epoch,ids=x.ids,**e,**dict(zip(cols,state)))
        cases.append(y)
    print('attempts',len(seen),'passes',len(cases),flush=True)
    if not cases:return
    a=pd.DataFrame(cases)
    a.to_csv(folder/'joint.csv.gz',index=False)
    m[m.id.isin(' '.join(a.ids+' '+a.extra).split())].to_csv(folder/'joint-obs.csv.gz',index=False)
    print(a.groupby(['assigned','seasons']).agg(count=('seed','size'),groups=('dad','nunique'),extras=('name','nunique'),best=('rms','min')).to_string())
    h=a[~a.assigned].copy()
    print('bright',sum(h.H<5.5),'predicted',sum(h.held<1),'both',sum((h.held<1)&(h.H<5.5)),flush=True)
    print(h.sort_values('rms').drop_duplicates('dad').head(20)[['fit','dad','n','m','seasons','name','code','rms','held','H','r','q','inc']].round(3).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
