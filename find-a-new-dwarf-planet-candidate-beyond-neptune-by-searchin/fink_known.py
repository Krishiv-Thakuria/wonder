"""Attempt a second season for catalogued, short-arc objects in Rubin alerts."""
import numpy as np,pandas as pd
import argparse
from sky import AS,DATA,norm,dot,vec,basis,tdb,elements
from orbit import Fit
from known import Catalog
from proximity import state
from duplicate import archive
from fink_search import output
from fink_orbits import obs
from verify_visits import residual
from astropy.time import Time

examples=[(9,'2025 MZ351',[170450754789704092,170503521730298219,170507921761239504,170525486278508796]),(28,'2025 MV399',[170591520819773959,170631096139514115,170644228571398750,170644235550720585,170666260527841867])]
def solve(a,start,epoch):
    sigma=np.where(a['code']==b'X05',.15,.20)
    return Fit(a['mjd'],a['code'],a['ra'],a['dec'],sigma,epoch=epoch,
               limits=(min(52000.,a['mjd'].min()-10),62200.)).solve(start)

def match(name,alerts,folder,cat=None):
    if cat is None:cat=Catalog()
    old=archive(name)
    assert len(old)>=4
    old=old[old['mjd']<alerts.mjd.min()-120]
    new=obs(alerts)
    j=np.flatnonzero(cat.name==name)[0]
    epoch=cat.t[j]
    start=state(cat,j)
    print(name,'published earlier',len(old),'span',np.ptp(old['mjd']),'alerts',len(new),'span',np.ptp(new['mjd']),flush=True)
    prior=solve(old,start,epoch)
    rd,cov,rho=prior.predict(new['mjd'],new['code'])
    err=norm(vec(*rd.T)-vec(new['ra'],new['dec']))*AS
    print('prior RMS',prior.rms,'nominal prediction errors',err.round(3),
          'major sigmas',np.sqrt(np.linalg.eigvalsh(cov)[:,1]).round(2),flush=True)
    # Also test an orbit determined by the first new alert and the past arc.
    updated=solve(np.r_[old,new[:1]],start,epoch)
    pre=residual(updated,new[1:])
    print('remaining predictions from first new alert',pre.round(4),flush=True)
    full=np.r_[old,new]
    fit=solve(full,start,epoch)
    el=elements(fit.state)
    print('joint RMS',fit.rms,'span',np.ptp(full['mjd']),'maximum',norm(fit.res).max(),
          'chi2',fit.chi2,'dof',len(full)*2-6,flush=True)
    print('elements', {k:round(float(v),5) for k,v in el.items()},flush=True)
    leave=[]
    for i,v in enumerate(new):
        other=np.abs(new['mjd']-v['mjd'])>.4
        x=solve(np.r_[old,new[other]],fit.state,epoch)
        est,co,_=x.predict(new['mjd'][i:i+1],new['code'][i:i+1])
        leave.append(float(norm(vec(*est.T)[0]-vec(v['ra'],v['dec']))*AS))
    val=alerts[['diaSourceId','mjd','ra','dec','band','mag','sn']].copy()
    val['residual']=norm(fit.res[-len(new):])
    val['heldNight']=leave
    print(val.round(7).to_string(index=False),flush=True)
    # Geocentric predictions with formal propagated errors, not search boxes.
    times=Time(['2027-05-01','2027-06-01','2027-07-01','2028-06-01']).mjd
    pos,c,_=fit.predict(times,'500')
    old_s=np.sqrt(np.linalg.eigvalsh(prior.predict(times,'500')[1])[:,1])
    new_s=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    print('future major sigmas prior',old_s.round(3),'joint',new_s.round(3),flush=True)
    label=name.replace(' ','_')
    np.savez(folder/(label+'-joint.npz'),state=fit.state,epoch=epoch,cov=fit.cov)
    val.to_csv(folder/(label+'-alerts.csv'),index=False)
    pd.DataFrame(dict(mjd=times,ra=pos[:,0],dec=pos[:,1],oldSigma=old_s,newSigma=new_s)).to_csv(
        folder/(label+'-predict.csv'),index=False)
    return fit

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cone',type=int)
    arg=p.parse_args()
    cat=Catalog()
    for j,name,ids in examples:
        if arg.cone is not None and arg.cone!=j:continue
        d=pd.read_csv(output(j)/'alerts.csv')
        match(name,d.set_index('diaSourceId',drop=False).loc[ids],output(j),cat)
