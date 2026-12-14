"""Orbit and withheld predictions for the B1 field association."""
import argparse
from astropy.time import Time
from survey_b1 import folder,target
import pandas as pd, numpy as np
from sky import rows,AS,norm,vec,elements,tdb,basis,observer
from orbit import Fit
from known import intersections,Catalog
from survey_expected import exact

groups=['IALN1Km','IYfp1LY']


def positions():
    d,f=target()
    d=d[['id','mjd','ra','dec','mag','filter']].copy()
    d['station']='W84'
    d['line']=0
    w=rows()
    q=w[(w['code']==b'W84')&np.isin(np.char.strip(w['name']),[z.encode() for z in groups])]
    a=pd.DataFrame({n:q[n] for n in ['mjd','ra','dec','mag','line']})
    a['id']=np.char.strip(np.char.decode(q['name']))
    a['filter']=np.char.strip(np.char.decode(q['band']))
    a['station']='W84'
    d=pd.concat([d,a],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    d['year']=Time(d.mjd.values,format='mjd').ymdhms.year
    assert len(d)==13 and d.year.nunique()==3
    return d,f


def solve(d,f,sigma=.20):
    return Fit(d.mjd.values,d.station.values,d.ra.values,d.dec.values,sigma,epoch=f.epoch,
               limits=(47700.,62500.)).solve(f.state)


def log(f):
    print('epoch',f.epoch,'rms',f.rms,'max',max(norm(f.res)),'chi2',f.chi2,flush=True)
    print({k:round(float(v),6) for k,v in elements(f.state).items()},flush=True)


def uncertainty(f):
    e=elements(f.state)
    scaled=np.linalg.cholesky(f.cov)
    sample=[elements(f.state+v) for v in np.random.default_rng(419).normal(size=(10000,6))@scaled.T]
    print('linear covariance propagated percentiles')
    print(pd.DataFrame(sample)[['a','e','q','inc','r']].quantile([.025,.16,.5,.84,.975]).round(6))
    return pd.DataFrame(sample)


def withhold(d,f):
    d=d.copy()
    d['residual']=norm(f.res)
    for y,v in d.groupby('year'):
        t=solve(d[d.year!=y],f)
        xy,cov,_=t.predict(v.mjd.values,v.station.values)
        delta=norm(vec(*xy.T)-vec(v.ra,v.dec))*AS
        axes=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        d.loc[v.index,'omitted']=delta
        d.loc[v.index,'major']=axes
        print('omit',y,'a',round(elements(t.state)['a'],3),'q',round(elements(t.state)['q'],3),
              'rms',round(np.mean(delta**2)**.5,4),'max',round(delta.max(),4),
              'sigma',round(np.median(axes),3),flush=True)
    return d


def predict(f,dts):
    t=Time(dts).mjd
    xy,c,_=f.predict(t,'500')
    eig,V=np.linalg.eigh(c)
    return pd.DataFrame(dict(utc=dts,ra=xy[:,0],dec=xy[:,1],major=np.sqrt(eig[:,1]),
          minor=np.sqrt(eig[:,0]),pa=np.degrees(np.arctan2(V[:,0,1],V[:,1,1]))%180))


def lookup(d,f):
    # Every prior visit with the same provisional names is in this fit.
    q=intersections(f.state,f.epoch)
    q.to_csv(folder/'intersections.csv',index=False)
    print('other matches',q[~q.name.isin(groups)].sort_values('sep').head(14).round(4).to_string(index=False))
    cat=Catalog()
    for year,z in d.groupby('year'):
        r=z.iloc[len(z)//2]
        v=cat.approx(float(tdb(r.mjd)),observer(np.array([r.mjd]),r.station)[0])
        sep=norm(v-vec(r.ra,r.dec))*AS
        nearby=[]
        for j in np.argsort(sep)[:20]:
            xy,_=exact(cat,j,z.mjd.values)
            dist=norm(vec(*xy.T)-vec(z.ra,z.dec))*AS
            nearby.append((round(float(min(dist)),2),cat.name[j].item()))
        print(year,'nearest',sorted(nearby)[:3],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--lookup',action='store_true')
    args=p.parse_args()
    d,base=positions()
    f=solve(d,base)
    log(f)
    x=withhold(d,f)
    print(x.round(5).to_string(index=False),flush=True)
    x.to_csv(folder/'orbit.csv',index=False,float_format='%.9f')
    np.savez(folder/'orbit.npz',state=f.state,epoch=f.epoch,cov=f.cov)
    time=['2017-09-15','2018-09-15','2022-09-15','2023-09-15','2024-09-15',
          '2025-09-15','2026-08-15','2026-09-15','2026-10-15','2027-09-15','2028-09-15']
    pred=predict(f,time)
    print(pred.round(6).to_string(index=False),flush=True)
    alt=solve(d,f,.2*np.sqrt(d.groupby(d.mjd.astype(int)).mjd.transform('size').to_numpy()))
    pred['capped']=predict(alt,time).major
    pred.to_csv(folder/'ephemeris.csv',index=False,float_format='%.8f')
    uncertainty(f)
    if args.lookup:lookup(d,f)
