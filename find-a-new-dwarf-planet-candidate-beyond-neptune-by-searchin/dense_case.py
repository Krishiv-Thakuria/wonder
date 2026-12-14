"""Test a two-season candidate from the high-density region."""
import numpy as np,pandas as pd
from survey_api import ROOT
from sky import rows,norm,vec,AS,elements,observer,tdb
from survey_fields import exposures
from b1_orbit import predict
from known import Catalog,intersections
from orbit import Fit
from types import SimpleNamespace
import json,time,argparse
from identify import ident

dest=ROOT/'dense'
key='dense-gri-1136'


def inputs():
    meta=json.loads((ROOT/'long'/(key+'.json')).read_text())
    s=meta['solutions'][0]
    w=rows()
    q=w[np.isin(np.char.strip(w['name']),[s['first'].encode(),s['second'].encode()])]
    itf=pd.DataFrame({k:q[k] for k in ['mjd','ra','dec','mag']})
    itf['code']=np.char.decode(q['code'])
    itf['id']=np.char.strip(np.char.decode(q['name']))
    d=pd.read_csv(dest/'gri-sources.csv.gz')
    d=d[d.id.isin(meta['ids'])].copy()
    d['code']='W84'
    a=pd.concat([d,itf],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    return a,SimpleNamespace(state=np.array(s['state']),epoch=s['epoch'])


def solve(x,s):
    return Fit(x.mjd.values,x.code.values,x.ra.values,x.dec.values,.2,
               epoch=s.epoch,limits=(53000,62500)).solve(s.state)


def audit(x,s,frozen=False):
    f=solve(x,s)
    f.report()
    out=x.copy()
    out['res']=norm(f.res)
    for k,q in out.groupby('id'):
        z=solve(out[out.id!=k],f)
        rd,c,_=z.predict(q.mjd.values,q.code.values)
        out.loc[q.index,'miss']=AS*norm(vec(*rd.T)-vec(q.ra,q.dec))
        out.loc[q.index,'major']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    print(out[['id','code','mjd','ra','dec','mag','res','miss','major']].round(4).to_string(index=False))
    if not frozen:print('other ITF matches',len(intersections(f.state,f.epoch))-len(x[x.code=='705']))
    print(predict(f,[str(y)+'-10-01' for y in [2014,2015,2016,2017,2018,2025,2026]]).round(4).to_string(index=False))
    np.savez(dest/'case.npz',state=f.state,cov=f.cov,epoch=f.epoch)
    out.to_csv(dest/'case.csv',index=False)
    return f


def images(x,f):
    e=exposures()
    e=e[e.ra.between(25,44)&e.dec.between(-13,4)].copy()
    e['mid']=e.mjd+e.exptime/172800.
    e=e[abs(e.mid-f.epoch)>130].copy()
    rd,cov,_=f.predict(e.mid.values,'W84')
    e['ra0'],e['dec0']=rd.T
    e['off']=norm(vec(*rd.T)-vec(e.ra,e.dec))*AS/3600
    e['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    e['Vlim']=e.depth95+e['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1})
    e=e[(e.off<.98)&(e.Vlim>22.8)].sort_values('sigma')
    e.to_csv(dest/'case-extra.csv',index=False)
    print(len(e),'deep visits',flush=True)
    print(e[['expnum','mid','filter','ra0','dec0','off','sigma','Vlim']].head(10).round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jpl',action='store_true')
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--images',action='store_true')
    args=p.parse_args()
    dest.mkdir(exist_ok=True,parents=True)
    if args.frozen:
        x=pd.read_csv('measurements/dense-case.csv',dtype={'code':str})
        s=SimpleNamespace(epoch=x.epoch.iloc[0],state=x.iloc[0][['x','y','z','vx','vy','vz']].to_numpy(dtype=float))
    else:x,s=inputs()
    f=audit(x,s,args.frozen)
    if not args.frozen or args.images:images(x,f)
    if args.jpl:
        for v in x.drop_duplicates('id').itertuples():
            try:
                z=ident('dense-'+v.id,v.mjd,v.code,v.ra,v.dec,.013)
                print(v.id,str(z.get('data_second_pass',z.get('warning','empty')))[:700],flush=True)
            except Exception as err:print('failed',v.id,repr(err)[:85],flush=True)
            time.sleep(12)
