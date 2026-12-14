"""Look for fast interlopers, excluding the putative distant point from the fit."""
import argparse,time,json
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import AS,norm,vec,basis
from dense_validation import out,dest,ROOT

def tracks(q,tree,obs,i):
    row=q.iloc[i]
    h=obs[i]
    ids=np.array(tree.query_ball_point(h,260./AS))
    dt=(q.mjd.to_numpy()[ids]-row.mjd)*24
    use=(abs(dt)<2.5)&(abs(dt)>.002)
    ids,dt=ids[use],dt[use]
    if len(ids)<3:return
    xy=(obs[ids]-h)@basis(h)[:2].T*AS
    start=np.flatnonzero((abs(dt)>.134)&(norm(xy)<101*abs(dt))&(norm(xy)>5.5*abs(dt)))
    if not len(start):return
    A=np.column_stack([np.ones(len(dt)),dt])
    best=None
    for k in start:
        delta=norm(xy-dt[:,None]*xy[k]/dt[k])
        for tol in [.85,.57,.41]:
            pick=delta<tol
            if sum(pick)<3 or np.ptp(dt[pick])<.14:break
            if len(set(dt[pick]))<sum(pick):break
            model=np.linalg.lstsq(A[pick],xy[pick],rcond=None)[0]
            delta=norm(xy-A@model)
        else:
            take=delta<.41
            if sum(take)<3 or np.ptp(dt[take])<.14 or len(set(dt[take]))<sum(take):continue
            model=np.linalg.lstsq(A[take],xy[take],rcond=None)[0]
            residual=norm(xy[take]-A[take]@model)
            speed=norm(model[1])
            miss=norm(model[0])
            scatter=np.sqrt(np.mean(residual**2))
            if miss>.52 or residual.max()>.45 or not 6.<speed<100.:continue
            rec=dict(others=int(sum(take)),miss=miss,speed=speed,rms=scatter,hours=np.ptp(dt[take]),
                     before=int(sum(dt[take]<0)),after=int(sum(dt[take]>0)),
                     support=' '.join(q.id.values[ids[take]]))
            if best is None or (-sum(take),miss)<(-best['others'],best['miss']):best=rec
    return best


def passing():
    tables=[]
    for b in ['gri','z']:
        for p in (out/b).glob('block-*.csv'):
            d=pd.read_csv(p)
            if 'hold' in d:
                tables.append(d[d.hold<1].assign(block=p.stem,band=b))
    if not tables:return pd.DataFrame()
    a=pd.concat(tables,ignore_index=True)
    a['key']=a.ids.str.split().map(lambda x:' '.join(sorted(x)))
    return a.sort_values('hold').drop_duplicates('key').reset_index(drop=True)


def run(minutes):
    q=pd.read_csv(dest/'all.csv.gz',usecols=['mjd','id','ra','dec','filter','mag','expnum','flags','err','V'])
    obs=vec(q.ra,q.dec)
    tree=cKDTree(obs)
    loc=pd.Series(np.arange(len(q)),index=q.id)
    end=time.monotonic()+minutes*60
    path=out/'motion.csv'
    hits=pd.read_csv(path).to_dict('records') if path.exists() else []
    processed=set(z['id'] for z in hits)
    while True:
        w=passing()
        if len(w):
            trial=set(' '.join(w.ids).split())
            for ident in sorted(trial-processed):
                i=int(loc[ident])
                result=tracks(q,tree,obs,i)
                hits.append(dict(id=ident,**(result or dict(others=0))))
                processed.add(ident)
            h=pd.DataFrame(hits)
            h.to_csv(path.with_suffix('.part'),index=False)
            path.with_suffix('.part').replace(path)
            fast=set(h[h.others>=3].id)
            support=set(' '.join(h.loc[h.others>=3,'support']).split()) if fast else set()
            q.iloc[loc.loc[sorted(trial|support)].values].to_csv(out/'members.csv',index=False)
            w['fast']=w.ids.str.split().map(lambda s:len(set(s)&fast))
            w.to_csv(out/'audited.part',index=False)
            (out/'audited.part').replace(out/'audited.csv')
            print('paths',len(w),'positions',len(trial),'fast positions',len(fast),
                  'contaminated',sum(w.fast>0),'clean',sum(w.fast==0),
                  'best clean',w[w.fast==0].hold.min(),flush=True)
        if time.monotonic()>end or (ROOT/'halt').exists():break
        time.sleep(120)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
