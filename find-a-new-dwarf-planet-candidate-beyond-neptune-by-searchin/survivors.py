"""Dissect the last two- and three-short-visit associations."""
from quick import subset
from tracks import load,group_rows
from refit import makefit
from sky import DATA,rows,AS,vec,norm,elements
from bridge import keys
from orbit import Fit
from astropy.time import Time
from photometry import geometry
import numpy as np,pandas as pd
from functools import lru_cache

@lru_cache(None)
def source(tag):
    a,b,c=subset(tag)
    if (DATA/tag/'obsid.npy').exists():
        return a,b,c,c,np.load(DATA/tag/'obsid.npy')
    return a,b,c,*load()

def candidate(tag,seed):
    e,a,s,df,idx=source(tag)
    r=a.loc[seed]
    names=r[['i','j','k']].values.astype(int)
    x=group_rows(df,idx,s.orig.values[names])
    extra=rows()[e[e.seed==seed].row.values]
    data=np.r_[x,extra]
    data=data[np.argsort(data['mjd'])]
    st=r[keys].values.astype(float)
    g=makefit(data,r.epoch,st)
    return g,data,st

def examine(tag,seed):
    g,raw,st=candidate(tag,seed)
    print(tag,seed,'state',g.state,'epoch',g.epoch)
    print({k:round(v.item(),4) for k,v in elements(g.state).items()})
    years=np.array([t.year for t in Time(raw['mjd'],format='mjd').datetime])
    print(pd.DataFrame.from_records(raw)[['mjd','name','code','ra','dec','mag','band']].to_string(index=False))
    for yr in np.unique(years):
        keep=years!=yr
        h=makefit(raw[keep],g.epoch,st)
        r=raw[~keep]
        co,cov,_=h.predict(r['mjd'],r['code'])
        miss=norm(vec(*co.T)-vec(r['ra'],r['dec']))*AS
        print('omit',yr,'RMS',round(np.mean(miss**2)**.5,4),'sigma',round(np.sqrt(np.linalg.eigvalsh(cov).max()),3))
    p,c,_=g.predict(np.array([55340.,55850.,56500.,57100.,58500.]),'F51')
    print(np.column_stack([p,np.sqrt(np.linalg.eigvalsh(c))]).round(3),flush=True)
def candidates(tag):
    d=pd.read_csv(DATA/tag/'independent.csv')
    return d.query('held<.5 and joint<.30 and a>0 and radius>28 and max90<2').seed.values

if __name__=='__main__':
    for tag in ['pivot','brief']:
        for s in candidates(tag):examine(tag,s)
