"""Check for a prior orbit even when no phase or sky position was supplied.

Use five mixed elements and only the first measured direction for the
inversion. Then test angular displacement at the rest of the epochs.
"""
from conventions import fetch,heliocentric,difference
from sky import AS,vec,lonlat,basis,observer,tdb,norm,dot,EQ2ECL,C,MU,SYSTEM,elements,unit
from season_fifth import predict
from astropy.time import Time
from scipy.optimize import least_squares
from orbit import Fit,Gravity
from functools import lru_cache
import numpy as np,pandas as pd
from pathlib import Path

@lru_cache(maxsize=1)
def table():
    d=pd.read_csv(fetch('catalog.csv')).dropna(subset=['a_au','e','i_deg','node_deg','peri_deg','last_obs'])
    d=d[(d.a_au>12)&(d.e<1)&(d.e>0)].reset_index(drop=True)
    d['epoch']=Time(d.last_obs.to_numpy(str)).tdb.mjd
    return d

def shortlist(x,cat=None):
    d=(table() if cat is None else cat).copy()
    t=x.mjd.to_numpy()[[0,-1]]
    obs=observer(t,'W84')
    u=vec(x.ra,x.dec)[[0,-1]]
    i,n,w=np.deg2rad(d[['i_deg','node_deg','peri_deg']].to_numpy()).T
    c,s=np.cos,np.sin
    g=np.stack([c(n),s(n),np.zeros(len(i))],axis=1)
    h=np.stack([-s(n)*c(i),c(n)*c(i),s(i)],axis=1)
    P=(g*c(w)[:,None]+h*s(w)[:,None])@EQ2ECL
    Q=(h*c(w)[:,None]-g*s(w)[:,None])@EQ2ECL
    e=d.e.to_numpy()
    p=d.a_au.to_numpy()*(1.-e**2)
    r=np.full(len(i),45.)
    for _ in range(9):
        z=u[0]@obs[0]
        rho=np.sqrt(np.maximum(r*r-obs[0]@obs[0]+z*z,0.))-z
        a=obs[0]+rho[:,None]*u[0]
        v=np.arctan2(dot(a,Q),dot(a,P))
        r=p/(1.+e*c(v))
    pos=r[:,None]*(P*c(v)[:,None]+Q*s(v)[:,None])
    vel=np.sqrt(SYSTEM/p)[:,None]*(-P*s(v)[:,None]+Q*(e+c(v))[:,None])
    b=np.c_[pos,vel]
    at=tdb(t[0])-rho/C
    uu=predict(b,tdb(t)-tdb(t[0]),obs)[0]
    dz=(uu-u)*AS
    d['gap']=norm(dz[:,0])
    d['drift']=norm(dz[:,1]-dz[:,0])
    d['metric']=np.hypot(d.gap/550.,d.drift/(2.+.58*np.ptp(t)))
    d['start']=at
    d[['x','y','z','vx','vy','vz']]=b
    return d.sort_values('metric')

@lru_cache(maxsize=1)
def gravity():return Gravity(49000.,63000.)

def solve(x,r):
    te=r.epoch
    obj=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=te)
    obj.g=gravity()
    state=r[['x','y','z','vx','vy','vz']].to_numpy(float)
    z=obj.g.integrate(state,r.start,te-1.,te+1.)([te])[0,:6]
    sun=-heliocentric(te,np.zeros(6))
    def residual(z):
        b=elements(z)
        h=elements(z-sun,MU)
        return np.array([(b['a']-r.a_au)/.004,(b['e']-r.e)/.00023,(b['inc']-r.i_deg)/.003,
            difference(h['node'],r.node_deg)/.005,difference(h['argperi'],r.peri_deg)/.022])
    step=np.array([2.e-6]*3+[1.e-10]*3)
    first=obj.v[0]
    axes=basis(first)[:2]
    def fun(z):
        u,j,_=obj.evaluate(z,obj.t[:1],obj.obs[:1])
        res=np.r_[residual(z),axes@(u[0]-first)*AS/.18]
        mat=np.stack([(residual(z+s)-residual(z-s))/(2.*a) for s,a in zip(np.diag(step),step)],axis=1)
        jac=np.vstack([mat,axes@j[0]*AS/.18])
        return res,jac
    last={}
    def cached(z):
        if 'z' not in last or not np.array_equal(last['z'],z):
            last.update(z=z.copy(),value=fun(z))
        return last['value']
    b=least_squares(lambda s:cached(s)[0],z,jac=lambda s:cached(s)[1],method='lm',x_scale='jac',max_nfev=14)
    pred=obj.evaluate(b.x,obj.t,obj.obs)[0]
    dz=AS*(pred-obj.v)
    err=norm(dz)
    disp=norm(dz-dz[0])
    return dict(id=r.id,epoch=te,a=r.a_au,H=r.H_V,first=r.first_obs,last=r.last_obs,
                gap=r.gap,drift=r.drift,score=norm(b.fun),firsterr=err[0],maxerr=max(err),
                rms=np.sqrt(np.mean(err**2)),motion=max(disp),n=len(x),
                **dict(zip(['x','y','z','vx','vy','vz'],b.x)))

def check(x,limit=4,cat=None):
    x=x.sort_values('mjd')
    d=shortlist(x,cat)
    rows=[]
    for _,r in d[d.metric<5.].head(limit).iterrows():
        try:rows.append(solve(x,r))
        except (ValueError,ArithmeticError,RuntimeError,np.linalg.LinAlgError):continue
    if rows:return pd.DataFrame(rows).sort_values('score')
    return pd.DataFrame()

if __name__=='__main__':
    from decam_colortest import timed
    w=Path('measurements/gct0320')
    x=timed(pd.read_csv(w/'positions.csv'),pd.read_csv(w/'visits.csv'))
    cat=pd.read_csv(w/'comparison.csv')
    cat['epoch']=Time(cat.last_obs.to_numpy(str)).tdb.mjd
    a=check(x.iloc[:15],cat=cat)
    print(a.T)
