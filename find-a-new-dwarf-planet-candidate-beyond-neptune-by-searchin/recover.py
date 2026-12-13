"""Blind four-frame motion search in the main CCD of the suggested field."""
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from astropy.time import Time
from sky import vec,basis,AS,observer,rows,DATA,norm
from cfht import field,ids
from pixels import catalog
from orbit import Fit
from alerts import dates

def itf(name='RL00js0'):
    a=rows()
    r=a[a['name']==name.encode().rjust(12)]
    return r[np.argsort(r['mjd'])]

def search(obs):
    cats=[catalog(i) for i in ids]
    t=np.array([c.mjd[0] for c in cats])
    o=observer(t,'T14')
    v=(vec(obs['ra'][0],obs['dec'][0])*64+observer(obs['mjd'][:1],'X05')[0]-o[0]-vec(*field)*64)/(obs['mjd'][0]-t[0])
    move=(v[None]*(t-t[0])[:,None]-o+o[0])@basis(vec(*field))[:2].T*AS/64
    print('trial offsets',move)
    a=[c[['east','north']].values for c in cats]
    trees=list(map(cKDTree,a))
    def match(d):
        dist,idx=zip(*[tr.query(a[0]+off) for tr,off in zip(trees,d)])
        w=np.max(dist,axis=0)
        return w,idx
    w,idx=match(move)
    j=w.argmin()
    best=pd.concat(c.iloc[[i[j]]] for c,i in zip(cats,idx))
    print('max departure',np.sort(w)[:5])
    print(best[['exp','mjd','ra','dec','sn','s','err','magG','magElixir']].to_string(index=False,float_format=lambda x:f'{x:.8f}'))
    print('negative controls: best max deviations for rotations of 45..315 deg')
    print([round(float(match(move@np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]]))[0].min()),3) for a in np.arange(1,8)*np.pi/4])
    return best

def fit_early(obs,best):
    fit=Fit(np.r_[obs['mjd'],best.mjd],np.r_[obs['code'],np.full(len(best),b'T14')],
            np.r_[obs['ra'],best.ra],np.r_[obs['dec'],best.dec],
            np.r_[np.full(len(obs),.13),np.full(len(best),.07)],epoch=60860.,limits=(55000,62500))
    return fit.solve(fit.initial(64.))

def main():
    obs=itf()
    best=search(obs)
    best.to_csv(DATA/'measured.csv',index=False)
    f=fit_early(obs,best)
    f.report()
    p,c,r=f.predict(Time(dates).mjd,'X05')
    print('June holdout predictions',p,'sigma',np.sqrt(np.linalg.eigvalsh(c)))
    np.savez(DATA/'prediction.npz',p=p,c=c,state=f.state,cov=f.cov)

if __name__=='__main__': main()
