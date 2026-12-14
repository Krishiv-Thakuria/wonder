"""Local displaced-path comparison for nine post-selected catalog recoveries."""
import numpy as np,pandas as pd
from sky import norm
from fink_precovery import precover,ROOT
def count(xy,cov,a,offsets):
    # A 1.5 degree catalog preselection covers all displaced ellipses with
    # radius below 2900 arcsec. Apply this cut to target and controls alike.
    c=cov+np.eye(2)*.25
    ok=(a['mjd']>=55000)&(5*np.sqrt(np.linalg.eigvalsh(c)[:,1])<2900)
    x=xy[ok]
    inv=np.linalg.inv(c[ok])
    # Only one historical label and station may contribute to a group.
    labels=np.unique(np.column_stack([a['name'][ok],a['code'][ok]]),axis=0,return_inverse=True)[1]
    tally=np.zeros((len(offsets),4),int)
    for j in range(0,len(offsets),64):
        delta=x[None,:,:]-offsets[j:j+64,None,:]
        d2=np.einsum('mni,nij,mnj->mn',delta,inv,delta)
        for i in np.flatnonzero((d2<25).any(axis=1)):
            for k,limit in enumerate([25,1]):
                good=d2[i]<limit
                tally[j+i,2*k]=sum(good)
                for lab in np.unique(labels[good]):
                    subset=(labels==lab)&good
                    if subset.sum()>=2 and np.ptp(a['mjd'][ok][subset])>.01:
                        tally[j+i,2*k+1]+=1
    return tally
def run():
    rng=np.random.default_rng(19591104)
    direction=rng.uniform(-np.pi,np.pi,4096)
    length=np.sqrt(rng.uniform(300**2,2400**2,4096))
    positions=np.vstack(([0.,0.],np.column_stack([np.cos(direction),np.sin(direction)])*length[:,None]))
    stats=[]
    for v in pd.read_csv(ROOT/'recoveries.csv').itertuples():
        sample=precover(v.name,ROOT/v.cone,controls=True)
        if sample is None:continue
        tally=count(*sample,positions)
        print(v.name,'target',tally[0].tolist(),'controls summed',tally[1:].sum(axis=0).tolist(),flush=True)
        stats.append(tally)
    total=np.sum(stats,axis=0)
    print('statistics: rows / groups at 5, then rows / groups at 1')
    print('target',total[0],'controls maxima',total[1:].max(axis=0),'sums',total[1:].sum(axis=0))
    print('per-trial >= target',sum(total[1:]>=total[0]),flush=True)
    np.savez(ROOT/'shifted.npz',offsets=positions,counts=np.stack(stats))
if __name__=='__main__':run()
