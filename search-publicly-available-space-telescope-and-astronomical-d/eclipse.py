"""Resolve the recurrence time of an eclipse inside a crowded TESS pixel."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import binned_statistic
from scan import read
from products import filenames
from download import lightcurve
from controls import RESULT,plt,INK,ORANGE,TEAL

WD=1174761001
RED=48184317
CASES=[(11,RED),(38,WD),(65,WD),(102,WD)]
P0=.2379106053819385   # Villanova TESS EB catalog, TIC 48184317


def curve(sec,tic):
    path=lightcurve(filenames(sec)[tic])
    m,t,c,ok,f,e=read(path)
    t=t[ok]; f=f[0,ok]; e=e[0,ok]
    # Fit a constant and the fundamental jointly with the eclipse later.
    # Scale to the sector median here.
    return t,f/np.median(f),e/np.median(f),m


def shape(z):
    return np.exp(-.5*np.abs(z)**2.6)


def fit_local(t,y,e):
    # Locate the folded minimum at the catalog trial period. Fit an empirical
    # profile including one broad harmonic and free phase drift across a visit.
    middle=t.mean()
    a=((t-middle)/P0+.5)%1-.5
    v,edges,_=binned_statistic(a,y,statistic='median',bins=100,range=(-.5,.5))
    tref=middle+P0*(edges[np.argmin(v)]+.005)
    phase=((t-tref)/P0+.5)%1-.5
    dt=(t-middle)/np.ptp(t)
    co,si=np.cos(2*np.pi*phase),np.sin(2*np.pi*phase)
    def jac(z):
        c,s,b,h,x,width,slope=z
        u=(phase-x-slope*dt)/width
        g=shape(u)
        dg=-h*g*1.3*np.sign(u)*abs(u)**1.6/width
        return np.column_stack([co,si,np.ones(len(y)),-g,dg,dg*u,dg*dt])/e[:,None]
    def residual(z):
        c,s,b,h,x,width,slope=z
        return (b+c*co+s*si-h*shape((phase-x-slope*dt)/width)-y)/e
    fit=least_squares(residual,[0.,0.,1.,.05,0.,.03,0.],jac=jac,loss='soft_l1',f_scale=2.,
                      bounds=([-1,-1,0,0,-.2,.004,-.1],[1,1,2,1,.2,.09,.1]))
    z=fit.x
    # Linearized sandwich covariance of robust estimating equations,
    # clustered by integer day. The result is conditional on the template.
    J=jac(z)
    r=residual(z)
    wt=1/np.sqrt(1+(r/2)**2)
    A=J.T@((wt**3)[:,None]*J)
    u=(r*wt)[:,None]*J
    day=np.floor(t)
    scores=np.array([u[day==i].sum(axis=0) for i in np.unique(day)])
    scores=scores@np.linalg.inv(A)
    cov=scores.T@scores*len(scores)/(len(scores)-1)
    err=np.sqrt(np.diag(cov))
    return dict(tref=tref+z[4]*P0,epoch_err=err[4]*P0,p=P0+z[6]*P0**2/np.ptp(t),
            p_err=err[6]*P0**2/np.ptp(t),depth=z[3],depth_err=err[3],
            width_min=2*(2*np.log(2))**(1/2.6)*z[5]*P0*1440)


def fit_global(d):
    # Bound cycle counts with the independent local period measurements,
    # then test all branches within ±5 cycles over the full baseline.
    epoch=d.tref.values
    err=d.epoch_err.values
    seed=np.average(d.p,weights=d.p_err**-2)
    nominal=int(round((epoch[-1]-epoch[0])/seed))
    trials=[]
    for n in range(nominal-5,nominal+6):
        x=np.rint((epoch-epoch[0])/(epoch[-1]-epoch[0])*n)
        A=np.column_stack([np.ones(len(d)),x])/err[:,None]
        elem=np.linalg.lstsq(A,epoch/err,rcond=None)[0]
        oc=epoch-elem[0]-x*elem[1]
        chi=((oc/err)**2).sum()
        cov=np.linalg.inv(A.T@A)*max(1,chi/(len(d)-2))
        trials.append((chi,elem,oc,cov,x))
    trials.sort(key=lambda x:x[0])
    print('alias check',[(v[4][-1],round(float(v[0]),2)) for v in trials[:3]])
    return trials[0]


def main():
    data=[curve(s,t) for s,t in CASES]
    d=pd.DataFrame([dict(tic=tic,sector=s,crowd=m['crowd'],**fit_local(t,y,e))
                for (s,tic),(t,y,e,m) in zip(CASES,data)])
    chi,(t0,p),oc,cov,cycles=fit_global(d)
    d['oc_seconds']=oc*86400
    d['cycle']=cycles
    print(d.round(9).to_string(index=False))
    print('reference',t0,'period',p,'errors',np.sqrt(np.diag(cov)), 'chi2',chi)
    return d,data,t0,p


if __name__=='__main__':main()
