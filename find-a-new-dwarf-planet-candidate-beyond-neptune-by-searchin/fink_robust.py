"""Cross-predict complete seasons with a shared frame error per year."""
from fink_three import datasets,elements_sigma
from prediction import fit
from sky import AS,vec,basis,tdb,observer,norm
from astropy.time import Time
from fink_archive import ROOT
from known import Catalog
from proximity import state
import json,numpy as np,pandas as pd

def run(shared=.08):
    cat=Catalog()
    out=[]
    for tag,p,parts,st,epoch in datasets():
        start=state(cat,np.flatnonzero(cat.name==tag.replace('_',' '))[0])
        a=np.concatenate(parts)
        d=pd.DataFrame({k:a[k] for k in ('ra','dec','mjd','code','mag','band')})
        d['sigma']=np.where(d.code==b'X05',.15,.2)
        d['year']=[x.year for x in Time(a['mjd'],format='mjd').datetime]
        f=fit(d,shared,start,epoch)
        d[['residual_e','residual_n']]=-f.res
        el=elements_sigma(f)
        days=['2027-05-01','2027-06-01','2027-07-01','2027-08-01','2028-06-01']
        pos,c,_=f.predict(Time(days).mjd,'500')
        major=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        rec=dict(name=tag,shared_arcsec=shared,frame='barycentric ICRF, au and au/d',epoch_mjd_tdb=epoch,
                 state=f.state.tolist(),covariance=f.cov.tolist(),rms=f.rms,chi2=f.chi2,dof=2*len(a)-6,
                 elements_au_deg=el,dates_utc=days,geocentric_ra_dec_degrees=pos.tolist(),
                 geocentric_covariance_arcsec2=c.tolist())
        (p/(tag+'-robust.json')).write_text(json.dumps(rec,indent=2,allow_nan=False))
        print(tag,'joint',round(f.rms,5),'chi',round(f.chi2,3),'dof',2*len(a)-6,'June major',round(major[1],4),
              'a',round(el['a'],5),'+-',round(el['aSigma'],5),flush=True)
        for year,b in d.groupby('year'):
            g=fit(d[d.year!=year],shared,start,epoch)
            t=b.mjd.values
            u,du,_=g.evaluate(g.state,tdb(t),observer(t,b.code.values))
            axes=basis(u)[:,:2]
            jac=(AS*axes@du).reshape(-1,6)
            err=AS*np.einsum('nij,nj->ni',axes,vec(b.ra.values,b.dec.values)-u)
            cov=jac@g.cov@jac.T+np.kron(np.diag(b.sigma.values**2)+shared**2,np.eye(2))
            whiten=np.linalg.solve(np.linalg.cholesky(cov),err.ravel())
            result=dict(name=tag,year=year,n=len(b),dof=2*len(b),chi2=whiten@whiten,
                        rms=np.sqrt(np.mean(norm(err)**2)),worst=norm(err).max())
            d.loc[b.index,['held_e','held_n']]=err
            out.append(result)
        for col in ['code','band']:d[col]=d[col].str.decode('ascii')
        d.to_csv(p/(tag+'-positions.csv'),index=False)
    q=pd.DataFrame(out)
    q.to_csv(ROOT/'robust.csv',index=False)
    print(q.round(5).to_string(index=False))
if __name__=='__main__':run()
