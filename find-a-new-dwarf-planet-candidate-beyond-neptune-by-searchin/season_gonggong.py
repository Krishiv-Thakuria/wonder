"""Positive control. Collapse 42 five-point paths before fitting one orbit."""
from pathlib import Path
import argparse
import pandas as pd,numpy as np
from astropy.time import Time
from season_images import outdir
from survey_api import ROOT
from survey_fields import exposures
from sky import norm,elements,AS,vec
from b1_orbit import solve,withhold,log
from survey_extend import Catalog,archive,state,predicted,rms
from fink_known import solve as reference
from orbit import Fit
from types import SimpleNamespace

name='(225088) Gonggong'


def extract():
    z=pd.read_csv(outdir/'audit.csv')
    w=z[z.tag.str.startswith('0103-')&(z.known_max<1)&(z.nearest==name)]
    print('five-point paths',len(w),'unique sets',w.ids.nunique(),'three seasons',sum(w.groups==3))
    d=pd.concat([pd.read_csv(outdir/(tag+'.csv')) for tag in w.tag],ignore_index=True)
    d=d.sort_values(['mjd','start']).drop_duplicates('id').copy()
    meta=exposures().drop_duplicates('expnum').set_index('expnum')
    d['filter']=d.expnum.map(meta['filter'])
    t=d.expnum.map(meta.mjd)+d.expnum.map(meta.exptime)/172800.
    assert max(abs(t-d.mjd))<1.e-6 and d.expnum.is_unique
    x=d[['id','expnum','mjd','ra','dec','mag','filter','flags']].copy()
    b=np.load(outdir/'0103-3-28789.npz')
    return x,SimpleNamespace(state=b['state'],epoch=float(b['epoch']))


def control(x,f):
    ROOT.mkdir(exist_ok=True,parents=True)
    x=x.copy().reset_index(drop=True)
    x['year']=Time(x.mjd.values,format='mjd').ymdhms.year
    x['station']='W84'
    g=solve(x,f)
    log(g)
    x=withhold(x,g)
    print('nights',x.mjd.astype(int).nunique(),'span',np.ptp(x.mjd))
    x.to_csv(ROOT/'gonggong.csv',index=False,float_format='%.10f')
    return x


def cross(x):
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    old=archive(name)
    dt=np.min(abs(old['mjd'][:,None]-x.mjd.values),axis=1)*86400
    x['seconds']=np.min(abs(old['mjd'][:,None]-x.mjd.values),axis=0)*86400
    other=old[dt>5]
    print('archive positions',len(old),'remaining after removing coincidences',len(other))
    assert len(other)>10
    g=reference(other,state(cat,j),cat.t[j])
    xy,_,_=g.predict(x.mjd.values,'W84')
    x['independent']=norm(vec(*xy.T)-vec(x.ra,x.dec))*AS
    print('public rms',g.rms,'predictions',rms(x.independent),'max',max(x.independent))
    print(x[['id','expnum','year','seconds','residual','omitted','independent']].round(4).to_string(index=False))
    x.to_csv(ROOT/'gonggong-reference.csv',index=False,float_format='%.10f')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--reference',action='store_true')
    args=p.parse_args()
    if args.frozen:
        x=pd.read_csv('measurements/gonggong.csv')
        f=SimpleNamespace(epoch=float(x.epoch.iloc[0]),state=x.iloc[0][['x','y','z','vx','vy','vz']].values.astype(float))
        x=x.drop(columns=['epoch','x','y','z','vx','vy','vz'])
    else:
        x,f=extract()
        a=x.copy()
        a['epoch']=f.epoch
        for k,n in enumerate(['x','y','z','vx','vy','vz']):a[n]=f.state[k]
        a.to_csv(ROOT/'gonggong-input.csv',index=False)
    x=control(x,f)
    if args.reference:cross(x)
