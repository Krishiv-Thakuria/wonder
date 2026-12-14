"""Check how much the close-date solutions depend on a single season."""
from survivors import source,candidates
from tracks import group_rows
from sky import DATA,rows,elements
from bridge import keys
from refit import makefit
from verify_visits import residual
from concurrent.futures import ProcessPoolExecutor
import pandas as pd,numpy as np

def cases(tag):
    e,a,s,d,ix=source(tag)
    obs=rows()
    for seed in candidates(tag):
        r=a.loc[seed]
        trip=r[['i','j','k']].values.astype(int)
        x=group_rows(d,ix,s.orig.values[trip])
        data=np.r_[x,obs[e[e.seed==seed].row.values]]
        yield tag,seed,data[np.argsort(data['mjd'])],r.epoch,r[keys].values.astype(float)

def check(case):
    tag,seed,x,t,st=case
    season=np.r_[0,np.cumsum(np.diff(x['mjd'])>140.)]
    out=[]
    for k in np.unique(season):
        keep=season!=k
        val=dict(tag=tag,seed=seed,season=k,t=x['mjd'][~keep].mean(),n=sum(~keep),
                 n_train=sum(keep),n_seasons=season.max()+1,rms=np.nan,sigma=np.nan,bound=False)
        if val['n_seasons']>=3 and keep.sum()>=4:
            try:
                # Start at the original triplet solution. This is a local
                # consistency check with the association already selected.
                g=makefit(x[keep],t,st)
                y=x[~keep]
                diff=residual(g,y)
                _,cov,_=g.predict(y['mjd'],y['code'])
                el=elements(g.state)
                val.update(rms=np.mean(diff**2)**.5,sigma=np.sqrt(np.linalg.eigvalsh(cov).max()),
                           train_rms=g.rms,bound=el['a']>0 and el['r']>28)
            except (RuntimeError,ValueError,np.linalg.LinAlgError,OverflowError,FloatingPointError):
                pass
        out.append(val)
    return out

def report(tag,d):
    q=d[d.tag==tag].copy()
    q.to_csv(DATA/tag/'season_omissions.csv',index=False)
    g=q.groupby('seed').agg(seasons=('season','size'),completed=('rms','count'),
                              max_rms=('rms','max'),max_sigma=('sigma','max'),bound=('bound','all'))
    complete=(g.seasons>=3)&(g.completed==g.seasons)
    print(tag,'seeds',len(g),'at least three seasons',sum(g.seasons>=3),'complete',complete.sum(),
          'all within 1',sum(complete&(g.max_rms<1)),
          'all within .5',sum(complete&(g.max_rms<.5)),
          'all within .5 and bound',sum(complete&g.bound&(g.max_rms<.5)),flush=True)
    print(g[complete].nsmallest(10,'max_rms').round(4).to_string(),flush=True)

if __name__=='__main__':
    items=[]
    for tag in ['near_brief','near_pivot']:
        items.extend(cases(tag))
        source.cache_clear()
    print('testing',len(items),flush=True)
    out=[]
    with ProcessPoolExecutor(max_workers=4) as executor:
        for j,results in enumerate(executor.map(check,items)):
            out.extend(results)
            if j%10==0:print(j,flush=True)
    for tag in ['near_brief','near_pivot']:report(tag,pd.DataFrame(out))
