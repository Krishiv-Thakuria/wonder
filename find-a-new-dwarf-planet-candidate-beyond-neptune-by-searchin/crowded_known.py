"""Reconcile the field 28 control paths with published observations of 2013 TV158."""
import argparse,hashlib
from pathlib import Path
import pandas as pd,numpy as np
from dense_validation import dest,out
from survey_extend import Catalog,state,solve,archive,rms
from survey_expected import exact
from sky import norm,vec,AS,elements
from b1_orbit import solve as fit
from types import SimpleNamespace

name='(437360) 2013 TV158'
sample=Path('measurements/tv158.csv')


def extract():
    d=pd.read_csv(out/'audited.csv')
    d=d[(d.nearest==name)&(d.catalogMax<1)&(d.block=='block-0030000')&(d.band=='gri')]
    print('paths',len(d))
    ids=set(' '.join(d.ids).split())
    other=set()
    total=0
    for r in d.itertuples():
        key=hashlib.sha256(r.key.encode()).hexdigest()[:14]
        path=out/'predictions'/(key+'.csv.gz')
        if not path.exists():continue
        a=pd.read_csv(path)
        extra=a[a.control==0]
        other.update(extra.id)
        total+=len(extra)
    print('positions',len(ids),'extra',total,'distinct',len(other),'exclusive',sorted(other-ids))
    a=pd.read_csv(out/'members.csv')
    a=a[a.id.isin(ids)].sort_values('mjd').reset_index(drop=True)
    assert len(a)==len(ids)
    a['station']='W84'
    for key in ['epoch','x','y','z','vx','vy','vz']:a[key]=d.iloc[0][key]
    a.to_csv(out/'tv158.csv',index=False)
    return a


def test(d,live):
    c=Catalog()
    j=np.flatnonzero(c.name==name).item()
    pred,_=exact(c,j,d.mjd.to_numpy())
    d['sep']=norm(vec(*pred.T)-vec(d.ra,d.dec))*AS
    b=SimpleNamespace(state=d.iloc[0][['x','y','z','vx','vy','vz']].values.astype(float),epoch=d.epoch.iloc[0])
    f=fit(d,b)
    print('observations',len(d),'nights',d.mjd.astype(int).nunique(),'days',np.ptp(d.mjd),
          'r',elements(f.state)['r'],'rms',f.rms,'worst catalog',d.sep.max(),flush=True)
    if not live:return
    data=archive(name)
    dt=abs(data['mjd'][:,None]-d.mjd.to_numpy())
    d['seconds']=dt.min(axis=0)*86400.
    keep=dt.min(axis=1)>.5
    print('public',len(data),'independent',sum(keep),'coincident',sum(d.seconds<5.))
    g=solve(data[keep],state(c,j),c.t[j])
    rd,cov,_=g.predict(d.mjd.values,'W84')
    d['error']=norm(vec(*rd.T)-vec(d.ra,d.dec))*AS
    d['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    print('prior RMS',g.rms,'predicted RMS',rms(d.error),'max',max(d.error),flush=True)
    print(d[['id','expnum','mjd','filter','mag','seconds','error','sigma']].round(4).to_string(index=False))
    out.mkdir(exist_ok=True,parents=True)
    d.to_csv(out/'tv158-independent.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    test(pd.read_csv(sample) if a.frozen else extract(),a.live)
