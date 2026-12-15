"""Apply the 2025+2026 gravitational fit and covariance to the isolated file."""
import numpy as np,pandas as pd
from scipy.interpolate import CubicSpline
from sky import AS,DATA,tdb,observer,earth,norm,unit,vec,basis,rows,C,stations
from orbit import Fit
from fink_search import ROOT

def precover(name,base,controls=False,retain=100):
    s=np.load(base/(name.replace(' ','_')+'-joint.npz'))
    f=Fit([60860.],'500',[0.],[0.],.2,epoch=float(s['epoch']),limits=(47880,61615))
    f.state,f.cov=s['state'],s['cov']
    daily=np.arange(47900.,61601.)
    at=f.g.integrate(f.state,f.epoch,47890.,61610.)
    o=earth(daily)
    t=daily.copy()
    for _ in range(4):
        q=at(t)[:,:3]-o
        t=daily-norm(q)/C
    path=CubicSpline(daily,unit(q))
    a=rows()
    selected=[]
    total=0
    for start in range(0,len(a),200000):
        b=a[start:start+200000]
        use=np.flatnonzero((b['mjd']>=47900)&(b['mjd']<60676))
        total+=len(use)
        r=b[use]
        close=norm(path(r['mjd'])-vec(r['ra'],r['dec']))*AS<5400
        selected.extend((start+use[close]).tolist())
    if not selected:return
    ids=np.array(selected)
    ids=ids[np.isin(a['code'][ids],list(stations()))]
    r=a[ids]
    rd,cov,rho=f.predict(r['mjd'],r['code'])
    u=vec(*rd.T)
    xy=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],vec(r['ra'],r['dec'])-u)
    if controls:return xy,cov,r
    # Add 0.5 arcsec per axis to accommodate astrometric scatter.
    chi=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(cov+np.eye(2)*.25),xy))
    v=pd.DataFrame(dict(row=ids,mjd=r['mjd'],site=np.char.decode(r['code']),
        label=np.char.decode(r['name']),mag=r['mag'],sep=norm(xy),sigma=np.sqrt(np.linalg.eigvalsh(cov)[:,1]),distance=chi))
    v=v.sort_values('distance')
    print(name,'screened',total,'close',len(v),'under 5',sum(chi<5),'closest',round(chi.min(),3),flush=True)
    if (chi<5).any():print(v[v.distance<5].head(20).round(3).to_string(index=False),flush=True)
    v.head(retain).to_csv(base/(name.replace(' ','_')+'-precovery.csv'),index=False)
if __name__=='__main__':
    for v in pd.read_csv(ROOT/'recoveries.csv').itertuples():
        precover(v.name,ROOT/v.cone)
