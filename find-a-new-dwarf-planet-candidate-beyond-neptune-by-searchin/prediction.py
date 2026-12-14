"""Leave out entire seasons and estimate sensitivity to common frame errors."""
import argparse
import numpy as np,pandas as pd
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from astropy.time import Time
from sky import DATA,AS,vec,norm,elements,tdb,observer
from pixels import project
from orbit import Fit
from validate import positions,samples
from recover import itf
from alerts import dates

def may19():
    from decam import subset,retrieve
    from decam_measure import run
    from background import analyse
    from legacy import request,frames,score
    s=subset()
    r=next(s[s.id.str.startswith('c4d_190514_040953')].itertuples())
    retrieve(r)
    run()
    m=pd.read_csv(DATA/'measurements.csv')
    q=next(m[m.id==r.id].itertuples())
    print(pd.DataFrame(analyse(q)).round(3).to_string(index=False))
    p=request(r.id.split('_ooi')[0],r.pred_ra,r.pred_dec)
    tests=[score(frame,[r.pred_ra,r.pred_dec]) for frame in frames(p)]
    print(pd.DataFrame([x for x in tests if x is not None]).round(4).to_string(index=False))

def observations():
    a=itf()
    b=pd.read_csv(DATA/'measured.csv')
    c=np.load(DATA/'cfht23.npz')
    m=pd.read_csv(DATA/'measurements.csv')
    s=m[m.id.str.startswith('c4d_190514_040953')].iloc[0]
    d=np.r_[b.mjd,s.mjd,float(c['t']),a['mjd'],Time(dates).mjd]
    co=np.vstack([b[['ra','dec']].values,[s.ra,s.dec],c['pos'],np.stack([a['ra'],a['dec']],-1),positions()])
    code=['T14']*4+['W84','T14']+['X05']*(len(a)+2)
    sd=[.07]*4+[.10,.10]+[.13]*len(a)+[.15,.15]
    return pd.DataFrame(dict(mjd=d,code=code,ra=co[:,0],dec=co[:,1],sigma=sd,year=[t.year for t in Time(d,format='mjd').datetime]))

def fit(d,common=0.,start=None,epoch=60860.,radius=64.):
    f=Fit(d.mjd.values,d.code.values,d.ra.values,d.dec.values,d.sigma.values,
          epoch=epoch,limits=(54000,63000))
    same=np.equal.outer(d.year.values,d.year.values)
    L=np.linalg.cholesky(np.diag(d.sigma.values**2)+common**2*same)
    def fun(st):
        p,du,_=f.evaluate(st,f.t,f.obs)
        f.res=AS*np.einsum('nij,nj->ni',f.axes,p-f.v)
        j=AS*np.einsum('nij,njk->nik',f.axes,du)
        f.J=solve_triangular(L,j.reshape(len(d),-1),lower=True).reshape(-1,6)
        return solve_triangular(L,f.res,lower=True).ravel()
    x=f.initial(radius) if start is None else start
    opt=least_squares(fun,x,jac=lambda _:f.J,x_scale='jac',ftol=1.e-11,xtol=1.e-14,max_nfev=50)
    if not opt.success:raise RuntimeError(opt.message)
    f.state=opt.x
    f.chi2=np.sum(fun(f.state)**2)
    f.rms=np.sqrt(np.mean(norm(f.res)**2))
    f.cov=np.linalg.inv(f.J.T@f.J)
    return f

def report():
    d=observations()
    for common in [0.,.08]:
        f=fit(d,common)
        print('common',common,'observations',len(d),'chi2',round(f.chi2,3),'dof',2*len(d)-6,'radial RMS',round(f.rms,4))
        print('state MJD 60860 TDB',f.state.tolist())
        spread=samples(f.state,f.cov)
        print(pd.DataFrame({'nominal':elements(f.state),'sigma':spread.std()}).round(6))
        for yr in sorted(d.year.unique()):
            train=d.year!=yr
            g=fit(d[train],common)
            test=d[~train]
            pred,cov,_=g.predict(test.mjd.values,test.code.values)
            diff=norm(vec(*pred.T)-vec(test.ra.values,test.dec.values))*AS
            print('omit',yr,'n',len(test),'rms',round(np.sqrt(np.mean(diff**2)),4),
                  'largest prediction sigma',round(np.sqrt(np.linalg.eigvalsh(cov).max()),4))
        if common:
            # Geocentre, 00:00 UTC. ICRF astrometric coordinates, no annual aberration.
            days=['2027-03-01','2027-04-01','2027-05-01','2027-06-01','2027-07-01','2027-08-01','2028-06-01']
            table=pd.DataFrame(dict(date=days))
            pos,cov,r=f.predict(Time(days).mjd,'500')
            table['ra'],table['dec']=pos.T
            table['delta']=r
            table['sigma_minor'],table['sigma_major']=np.sqrt(np.linalg.eigvalsh(cov)).T
            print(table.round(7).to_string(index=False))
            table.to_csv(DATA/'ephemeris.csv',index=False)
            np.savez(DATA/'updated.npz',state=f.state,cov=f.cov)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--download',action='store_true')
    if p.parse_args().download:may19()
    report()
