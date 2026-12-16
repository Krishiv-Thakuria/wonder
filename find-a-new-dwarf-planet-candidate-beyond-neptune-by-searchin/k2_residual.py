"""Estimate K2 pointing variations and varying star profiles from the science data."""
from k2_observe import *
from scipy.ndimage import uniform_filter

def files(n=96):
    return [root/f'{k}.npz' for k in keys()[:n] if (root/f'{k}.npz').exists()]

def series(paths,rect):
    T=[];world=[];headers=[];images=[]
    mask=[]
    for path in sorted(paths):
        if stop():raise SystemExit
        a,h,t=load(path)
        if h['QUALITY']&~(8192|128|16384):continue
        if np.isfinite(a[rect]).mean()<.60:continue
        T.append(t);world.append(wcs(h));headers.append(h)
        images.append(a[rect].copy())
    return np.array(T),world,headers,np.stack(images)

def scatter(a,axis=None):
    return np.median(abs(a-np.median(a,axis=axis,keepdims=True)),axis=axis)*1.48260222

def remove(a,npc=None):
    # Local temporal modes remove the common signature of pointing and
    # focus changes at each pixel. Train only on well sampled pixels.
    n,ny,nx=a.shape
    d=a.reshape(n,-1)
    valid=np.isfinite(d).all(axis=0)
    u=d[:,valid]
    bad=np.zeros((n,ny*nx),bool)
    zero=np.zeros(a.shape,np.float32)
    if u.shape[1]<350:return zero,zero,dict(rank=0)
    med=np.median(u,axis=0)
    diff=u-u.mean(axis=0)
    scale=np.maximum(np.sqrt(med/1625.),.6)
    clip=np.maximum(scatter(diff,0),6*scale)
    normed=diff/clip
    train=(abs(normed).max(axis=0)<8.)&(med<14000.)
    if train.sum()<250:return zero,zero,dict(rank=0)
    def modes(train):
        z=diff[:,train]/scale[train]
        z=z.astype(float)
        v,b=np.linalg.eigh(z@z.T/len(z.T))
        v=np.maximum(v,0.)
        rank=min(max(2,int((v>np.median(v[1:max(3,n//2)])*2.4).sum())),max(2,int(.30*n)),24) if npc is None else npc
        B=b[:,-rank:].astype('f4')
        return v,rank,B
    val,rank,B=modes(train)
    resid=diff-B@(B.T@diff)
    # Remove strong variables, aperture edges and other outliers from the basis.
    ratio=np.sqrt(np.mean(resid**2,axis=0))/scale
    train&=ratio<3.5*np.median(ratio)
    if train.sum()>325:
        val,rank,B=modes(train)
        resid=diff-B@(B.T@diff)
    retained=1.-np.sum(B**2,axis=1)-1./n
    std=np.maximum(scatter(resid,0)/np.sqrt(max(.2,np.median(retained))),scale*.92)
    field=resid/std/np.sqrt(np.maximum(retained[:,None],.22))
    frame=np.maximum(scatter(field[:,train],axis=1),.8)
    good=(retained>.18)&(frame<3.)
    sig=std[None,:]*frame[:,None]/np.sqrt(np.maximum(retained[:,None],.18))
    field=field/frame[:,None]
    obs=np.zeros((n,nx*ny),'f4')
    weight=np.zeros_like(obs)
    obs[:,valid]=np.where(good[:,None],field,0.)
    weight[:,valid]=np.where(good[:,None],1./sig,0.)
    info=dict(rank=rank,area=valid.sum(),train=train.sum(),kept=good.sum(),floor=np.median(scale),
              raw=np.median(clip),noise=np.median(std),eff=np.median(sig[good]) if good.any() else np.inf,
              p10=np.percentile(std,10),minvar=np.sqrt(val[1]),lastvar=np.sqrt(val[-rank-1]))
    return obs.reshape(a.shape),weight.reshape(a.shape),info

def matched(z,w,sigma=.72):
    # PSF filter in the detector plane. Reject isolated large impulses.
    w=w.copy()
    w[abs(z)>16.]=0.
    def blur(x,s):return gaussian_filter(x,(0,s,s),truncate=3.8)
    p=blur(np.clip(z,-6.,6.)*w,sigma)
    q=blur(w**2,sigma/np.sqrt(2))/(4*np.pi*sigma*sigma)
    usable=(w>0)&(q>.002)
    out=np.where(usable,p/np.sqrt(np.maximum(.0001,q)),0.)
    for i,b in enumerate(out):
        if usable[i].sum()<150:continue
        s=scatter(b[usable[i]])
        if s>.35:out[i]/=s
    return out,np.where(usable,np.sqrt(q),0.)

def diagnose(n=96):
    paths=files(n)
    rect=np.s_[380:604,320:544]
    t,w,h,cube=series(paths,rect)
    print(len(t),'frames',np.ptp(t),'days',flush=True)
    for rank in list(range(2,min(len(t)-2,13),2))+[None]:
        z,u,info=remove(cube,rank)
        q,v=matched(z,u)
        ok=v>0
        print(rank,{k:round(float(r),3) for k,r in info.items()},'effective rate noise',
            round(1./np.median(v[ok]),3) if ok.any() else None,'strong',sum((q[ok]>5).ravel()),flush=True)
if __name__=='__main__':diagnose()
