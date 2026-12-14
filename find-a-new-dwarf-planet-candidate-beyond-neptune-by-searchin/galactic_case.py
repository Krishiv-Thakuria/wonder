"""Five-point fit in the plane. Check each omission and all nearby raw fields."""
import argparse,json,hashlib
from pathlib import Path
import pandas as pd,numpy as np
from galactic_fields import base,fields,exposures
from galactic_wider import pilot
from sky import AS,norm,vec,elements
from orbit import Fit
from survey_api import ROOT
from crowded_confirmation import filters,cols
from known import intersections

label='002-769-161039'
folder=base/'relaxed'
sample=Path('measurements/plane70.csv')


def model(frozen):
    if frozen:d=pd.read_csv(sample)
    else:
        d=pd.read_csv(folder/(label+'.csv')).sort_values('mjd').reset_index(drop=True)
        b=np.load(folder/(label+'.npz'))
        d['epoch']=float(b['epoch'])
        for col,v in zip(cols,b['state']):d[col]=v
        d.to_csv(folder/'plane70.csv',index=False)
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=d.epoch.iloc[0],
          limits=(53000,62500)).solve(d.iloc[0][cols].values.astype(float))
    return d,f


def omitted(d,f):
    print('rms',f.rms,'days',np.ptp(d.mjd),elements(f.state))
    print('H',np.median(d.V.values-5*np.log10(norm(f.state[:3])*norm(f.state[:3]-f.obs))))
    rows=[]
    for i,r in d.iterrows():
        a=d.drop(i)
        g=Fit(a.mjd.values,'W84',a.ra.values,a.dec.values,.20,epoch=f.epoch,
              limits=(53000,62500)).solve(f.state)
        rd,c,_=g.predict(np.array([r.mjd]),'W84')
        err=AS*norm(vec(r.ra,r.dec)-vec(*rd[0]))
        major=np.sqrt(np.linalg.eigvalsh(c[0])[1])
        e=elements(g.state)
        rows.append(dict(id=r.id,error=err,sigma=major,a=e['a'],q=e['q'],r=e['r']))
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    rng=np.random.default_rng(2945)
    sample=np.array([list(elements(s).values()) for s in rng.multivariate_normal(f.state,f.cov,size=1500)])
    print('linearized covariance samples',pd.DataFrame(sample,columns=elements(f.state).keys()).quantile([.025,.5,.975]).round(2).to_string())


def predict(d,f):
    e=exposures().sort_values('mjd').reset_index(drop=True)
    e=e[(abs(e.dec+27.)<9)&(abs(e.ra-271.)<9)].copy()
    e['mid']=e.mjd+e.exptime/172800.
    a=e[np.min(abs(e.mid.values[:,None]-d.mjd.values),axis=1)>.55].copy()
    rd,cov,_=f.predict(a.mid.values,'W84')
    a['ra0'],a['dec0']=rd.T
    a['sep']=AS*norm(vec(a.ra,a.dec)-vec(*rd.T))/3600
    a['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    a['margin']=a.depth95+a['filter'].map(filters)-d.V.median()
    a=a[a.sep<1.12].copy().reset_index(drop=True)
    a.to_csv(folder/'plane70-predictions.csv',index=False)
    print('predicted',len(a),'nights',a.mid.astype(int).nunique(),'precise',sum(a.sigma<1.5),flush=True)
    return a


def direct(e):
    found=[]
    total=0
    t=e.mjd.values
    sky=vec(e.ra0,e.dec0)
    for r in fields().itertuples():
        file=base/f'{r.tile:03d}.csv.gz'
        if not file.exists():continue
        inside=AS*norm(vec(r.ra,r.dec)-sky)<3600*r.radius
        if not sum(inside):continue
        x=pd.read_csv(file)
        u=x.mjd.values
        j=np.searchsorted(t,u)
        l=np.maximum(0,j-1)
        j=np.minimum(j,len(t)-1)
        j=np.where(abs(t[l]-u)<abs(t[j]-u),l,j)
        ok=(abs(t[j]-u)<.000006)&inside[j]
        y=x[ok].copy()
        j=j[ok]
        total+=len(y)
        y['expnum']=e.expnum.values[j]
        y['sep']=AS*norm(sky[j]-vec(y.ra,y.dec))
        y['sigma']=e.sigma.values[j]
        y['tile']=r.tile
        print('tile',r.tile,'covered visits',len(np.unique(j)),'positions',len(y),
              'nearest',min(y.sep,default=np.inf),flush=True)
        found.append(y[y.sep<20])
    if found:
        a=pd.concat(found,ignore_index=True).sort_values('sep')
        a.to_csv(folder/'plane70-checks.csv',index=False)
        print('tested',total,'within 3 arcsec',sum(a.sep<3),'within 20',len(a))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--search',action='store_true')
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    d,f=model(a.frozen)
    omitted(d,f)
    if a.search:
        folder.mkdir(exist_ok=True,parents=True)
        direct(predict(d,f))
    if a.itf:print('anonymous',intersections(f.state,f.epoch).head(10))
