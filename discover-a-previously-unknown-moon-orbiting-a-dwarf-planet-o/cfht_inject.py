"""Forced September 18 test against empirical pairs at many true positions."""
from cfht_pair import *
import sys
def positions():
    radii=np.array([.10,.15,.20,.25,.30,.35,.40,.50,.65,.80,1.0,1.2])
    r,th=np.meshgrid(radii,np.arange(72)*np.pi/36,indexing='ij')
    return radii,np.c_[r.ravel()*np.sin(th.ravel()),r.ravel()*np.cos(th.ravel())]
def calibrate(data,n):
    radii,xy=positions()
    rng=np.random.default_rng(20220918)
    # Keep identical sky offsets between frames relative to moving target.
    blank=rng.uniform(-118,118,(3500,2))
    bg=[]
    for name,a,sig,f,idx,v,M,t in frames():
        if not name.startswith('27837'):continue
        pos=(blank/5.38)@M+f[:2]
        pos=np.rint(pos).astype(int)
        bg.append(a[Y[use]+pos[:,1,None],X[use]+pos[:,0,None]]/f[2])
    bg=np.array(bg)
    scales=np.array([d[-1] for d in data])
    good=(abs(bg)/scales[:,None,None]).max(axis=(0,2))<7
    bg=bg[:,good][:,:n]
    print('noise tracks',bg.shape,flush=True)
    assert bg.shape[1]==n
    for drop in sorted(set.intersection(*(set(d[3]) for d in data))):
        num=0.;den=0.;noise=0.;base=0.;gain=0.
        for j,((z,c,M,lib,sig),p) in enumerate(zip(data,templates(data,drop))):
            uv=xy@M+c
            def models(psf):
                return ndi.map_coordinates(psf,[Y[use]+13-uv[:,1,None],X[use]+13-uv[:,0,None]],order=5,prefilter=False)
            fit=sample(p,*c)
            dx=(sample(p,*(c+[.02,0]))-sample(p,*(c-[.02,0])))/.04
            dy=(sample(p,*(c+[0,.02]))-sample(p,*(c-[0,.02])))/.04
            # Conservative noise approximation in normalized peak units.
            shot=np.sqrt(.00035*np.maximum(fit,0))
            err=np.sqrt(sig**2+shot**2)
            Q=np.linalg.qr(np.stack([fit,dx,dy,np.ones_like(fit),X[use],Y[use]]).T/err[:,None])[0]
            b=models(p)/err
            H=(b-(b@Q)@Q.T)/err
            den+=np.sum((H*err)**2,axis=1)
            num+=H@z[use]
            held=ndi.spline_filter(lib[drop],order=5)
            base+=H@sample(held,*c)
            gain+=np.sum(H*models(held),axis=1)
            noise+=H@(bg[j]+rng.normal(size=bg[j].shape)*shot).T
        for ratio in [.04,.06,.08,.10]:
            sim=(base+ratio*gain)/(1+ratio)
            # Independent fitted amplitude at every location, no maximization.
            count=(noise+sim[:,None]<=num[:,None]).sum(axis=1)
            for r,c0,n0 in zip(radii,count.reshape(-1,72),(num/den).reshape(-1,72)):
                print(drop,ratio,r,round(n0.max(),4),c0.max(),sum(c0>=.05*n),n,flush=True)
if __name__=='__main__':calibrate(prepare(),int(sys.argv[1]))
