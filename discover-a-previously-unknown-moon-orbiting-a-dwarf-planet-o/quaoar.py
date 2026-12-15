"""Multi-visit Keplerian search. Distance and pole fixed over the short arc."""
import numpy as np
from search import *
from itertools import permutations
import sys,time
K=48
Y,X=np.mgrid[-K:K+1,-K:K+1]
R=np.hypot(X,Y)
def readq():
    frames=[]; times=[]; cds=[]
    for key,rs in group(['QUAOAR']).items():
        if not key[1].startswith('iff6') or key[1]=='iff607':continue
        v=[]
        for r in rs:
            a,cd,(u,w),amp,width,_,_=locate(r)
            assert amp>25000 and width<2
            stamp=ndi.map_coordinates(a,[Y+w,X+u],order=1)
            v.append(stamp-np.median(stamp[R>40]))
        frames.append(v)
        cds.append(cd)
        times.append(np.mean([r['t_min']+r['t_exptime']/172800 for r in rs]))
    assert len(frames)==6 and all(len(f)==4 for f in frames)
    return np.array(frames),np.array(cds),np.array(times)
def reduce(frames):
    # Dithered median per visit, then subtract the typical detector-frame PSF.
    v=np.median(frames,axis=1)
    ref=np.median(v,axis=0)
    return np.array([score(np.where(R<4,0,a-ref)) for a in v])
def basis(ra,dec):
    a,d=np.deg2rad([ra,dec])
    return np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)],[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]])
def predict(a,phase,t,cd,pole=(259.5,55.),gm=80.5):
    # km, radians, MJD, arcsec per pixel, equatorial deg, km^3/s^2
    back=basis(*pole)[:2].T
    sky=basis(280.2,-14.9)[:2]@back
    m=np.linalg.inv(cd)@sky*206264.806/(41.64*149597870.7)
    theta=phase[...,None]+86400*(t-t[0])*np.sqrt(gm/a[...,None]**3)
    return np.einsum('vij,...vj->...vi',m,a[...,None,None]*np.stack([np.cos(theta),np.sin(theta)],axis=-1))
def samples(s,xy):
    return np.stack([ndi.map_coordinates(im,[K+p[:,1],K+p[:,0]],order=1) for im,p in zip(s,xy.transpose(1,0,2))],axis=1)
def statistic(z):
    # Limit the leverage of a single cosmic-ray coincidence or known moon.
    z=np.clip(z,-4,5)
    return (z.sum(axis=1)-z.max(axis=1))/np.sqrt(z.shape[1]-1)
def grid(t,cd,lo=3500,hi=11000,step=5,n=128):
    a,p=np.meshgrid(np.arange(lo,hi+1,step,dtype=float),np.arange(n)*2*np.pi/n,indexing='ij')
    a,p=a.ravel(),p.ravel()
    xy=predict(a,p,t,cd)
    return a,p,xy
def classify(s,xy):
    vals=statistic(samples(s,xy))
    return vals.argmax(),vals.max()
def report(s,t,cd):
    for i,z in enumerate(s):
        print(i,round(t[i],4),[(round(float(v),2),int(x),int(y)) for v,x,y in peaks(z,5,42)[:4]])
    a,p,xy=grid(t,cd)
    idx,val=classify(s,xy)
    print('best',val,a[idx],p[idx],np.round(xy[idx],2),np.round(samples(s,xy[idx:idx+1]),2),flush=True)
    return a,p,xy
if __name__=='__main__':
    f,cd,t=readq()
    s=reduce(f)
    report(s,t,cd)
    a,p,xy=grid(t,cd,12000,14500)
    i,val=classify(s,xy)
    print('Weywot control, tied saturated scores possible',val,a[i],np.round(samples(s,xy[i:i+1]),2))
