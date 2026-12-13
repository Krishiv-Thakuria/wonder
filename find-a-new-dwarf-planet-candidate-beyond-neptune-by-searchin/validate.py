"""Compare the unfit June alert positions to 2016+2025 predictions, then refit."""
from alerts import alerts,dates,get_stamp
from recover import itf
from sky import DATA,AS,vec,norm,basis,elements,tdb,observer
from pixels import project
from astropy.io import fits
from astropy.time import Time
from orbit import Fit
from anchors import colors
import numpy as np
import pandas as pd

def positions():
    r=[]
    for alert in alerts:
        with fits.open(get_stamp(alert)) as h:
            hdr=h[0].header
            r.append([hdr['CRVAL1'],hdr['CRVAL2']])
    return np.array(r)

def joint(a,b,r,limits=(45000,64200)):
    t=np.r_[a['mjd'],b.mjd,Time(dates).mjd]
    code=np.concatenate([a['code'],[b'T14']*len(b),[b'X05']*2])
    sigma=np.r_[[.13]*len(a),[.07]*len(b),[.15]*2]
    f=Fit(t,code,np.r_[a['ra'],b.ra,r[:,0]],np.r_[a['dec'],b.dec,r[:,1]],sigma,epoch=60860.,limits=limits)
    return f.solve(f.initial(64.))

def samples(state,cov,n=2000):
    clones=np.random.default_rng(462).multivariate_normal(state,cov,n,method='cholesky')
    return pd.DataFrame([elements(s) for s in clones])

def size(a,f):
    # Adopt typical red TNO colours as a bracket. No direct diameter measurement.
    r=norm(f.state[:3])
    delta=np.median(norm(f.state[:3]-f.obs[:len(a)]))
    alpha=np.rad2deg(np.arccos((r*r+delta*delta-1)/(2*r*delta)))
    H=np.array([i['mag']+colors[i['band'].decode()] for i in a])-5*np.log10(r*delta)-.14*alpha
    hv=np.median(H)
    print('V proxy H',hv,'scatter',np.std(H),'phase angle',alpha)
    for pv in [.04,.06,.07,.08,.10,.12,.16,.25]:
        print('pV',pv,'D(km)',round(1329/np.sqrt(pv)*10**(-hv/5)))
    print('Max pV at D=400',(1329/400*10**(-hv/5))**2)

if __name__=='__main__':
    a=itf()
    b=pd.read_csv(DATA/'measured.csv')
    r=positions()
    pred=np.load(DATA/'prediction.npz')
    for o,v,c in zip(r,pred['p'],pred['c']):
        e=project(o[None],v)[0]
        print('O-C arcsec',e,'radial',norm(e),'Mahalanobis',np.sqrt(e@np.linalg.inv(c+.15**2*np.eye(2))@e))
    f=joint(a,b,r)
    f.report()
    print('formal 1 sigma',samples(f.state,f.cov).std())
    size(a,f)
    np.savez(DATA/'joint.npz',state=f.state,cov=f.cov)
