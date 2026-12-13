"""Sensitivity checks on the fixed (non-optimized) PS1 prediction."""
import numpy as np
import pandas as pd
from astropy.time import Time
from sky import DATA

def run(folder=DATA):
    d=pd.read_csv(folder/'ps1-measure.csv')
    a=np.load(folder/'ps1-scores.npz')
    z=a['signal'][:,:,np.argmin(abs(a['grid']))]
    w=d.weight.values
    use=np.isfinite(z[:,0])
    night=d.night.values
    year=np.array([q.year for q in Time(d.mjd.values,format='mjd').datetime])
    print('contributing nights',len(np.unique(night[use])))
    def score(mask,weights=w):
        sel=mask&use
        Z=z[sel]
        W=weights[sel,None]*np.isfinite(Z)
        stat=np.nansum(Z*W,axis=0)/np.maximum(1.e-8,np.sqrt(np.sum(W*W,axis=0)))
        null=stat[1:]
        return (stat[0]-np.median(null))/(1.4826*np.median(abs(null-np.median(null)))),np.sum(null>=stat[0])
    print('common target frames, controls higher',score(use))
    print('equal weights',score(use,np.ones(len(w))))
    print('early',score(year<=2011),'late',score(year>=2012))
    for k in np.unique(year):
        print('drop',k,score(year!=k))
    for b in np.unique(d.band):
        print('drop',b,score(d.band.values!=b))
    leave=[score(night!=k)[0] for k in np.unique(night[use])]
    print('drop one night',min(leave),max(leave))
    # Randomize a local offset for each distinct night, preserving intranight
    # correlations. Match the target's contributing rows exactly.
    rng=np.random.default_rng(239)
    control=np.zeros(100000)
    for k in np.unique(night[use]):
        sel=(night==k)&use
        null=z[sel,1:]
        valid=np.all(np.isfinite(null),axis=0)
        samples=(w[sel]@null[:,valid])
        if len(samples)<20: raise ValueError(('limited control sites',k,len(samples)))
        control+=rng.choice(samples,size=len(control))
    target=w[use]@z[use,0]
    print('night-resampled controls >= target',np.sum(control>=target),'/',len(control))
    print('standard units for night resampling',(target-control.mean())/control.std())
if __name__=='__main__':run()
