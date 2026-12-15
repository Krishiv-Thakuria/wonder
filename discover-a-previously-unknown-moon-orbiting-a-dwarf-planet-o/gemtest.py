"""Empirical unresolved-pair tests on the two 2009 J-band sequences."""
from groundfit import *
import sys
Y,X=np.mgrid[-10:11,-10:11]
inner=(X*X+Y*Y<=36)
def cut(im,c):
    return ndi.map_coordinates(im,[Y+c[1],X+c[0]],order=3,prefilter=False)
def normalized(im):
    f=im-np.median(im[(X*X+Y*Y)>60])
    return f/f[inner].sum()
def inputs(key,rs):
    fn=cache/('gem'+key[0]+'.npz')
    if fn.exists():
        d=np.load(fn)
        return [d[k] for k in ('target','lib','flux','blank')]
    a,p,tr=align(key,rs)
    st=stars(a,p)[:5]
    rng=np.random.default_rng(444030)
    candidate=rng.uniform(-245,245,size=(3500,2))
    loc=[];target=[];lib=[];flux=[];blank=[]
    for im,c,dr in zip(a,p,tr):
        lib.append([normalized(cut(im,peak(im,*(c+[x,y]))[:2])) for _,x,y in st])
        f=peak(im,*(c+dr+coords[key[0]]))
        t=cut(im,f[:2])
        t-=np.median(t[(X*X+Y*Y)>60])
        target.append(t)
        flux.append(f[2]/np.median(np.max(lib[-1],axis=(1,2))))
        # Identical sky path relative to the stars, translated by a random vector.
        z=ndi.map_coordinates(im,[Y+candidate[:,1,None,None]+c[1]+dr[1],X+candidate[:,0,None,None]+c[0]+dr[0]],order=3,prefilter=False)
        blank.append(z)
    blank=np.array(blank).transpose(1,0,2,3)
    # Remove fields contaminated by a bright unrelated source.
    scale=np.median(abs(blank),axis=(0,2,3))*1.4826
    good=np.max(np.abs(blank)/scale[None,:,None,None],axis=(1,2,3))<9
    print('usable blanks',sum(good),flush=True)
    blank=blank[good][:1024]
    np.savez(fn,target=target,lib=lib,flux=flux,blank=blank)
    return np.array(target),np.array(lib),np.array(flux),blank
def projection(lib,flux,blank):
    # Linearized marginalization over flux, centroid and local background.
    th=np.arange(0,360,10)*np.pi/180
    rr=np.arange(1.25,3.51,.25)
    rad,angle=np.meshgrid(rr,th)
    dx,dy=(rad*np.cos(angle)).ravel(),(rad*np.sin(angle)).ravel()
    projs=[];signals=[];sigmas=[]
    for j,t in enumerate(lib):
        ref=np.median(t,axis=0)
        gy,gx=np.gradient(ref)
        Q,_=np.linalg.qr(np.stack([ref,gy,gx,np.ones_like(ref),X,Y])[:,inner].T)
        P=np.eye(len(Q))-Q@Q.T
        projs.append(P)
        prof=ndi.map_coordinates(ref,[Y[inner]+10-dy[:,None],X[inner]+10-dx[:,None]],order=3)
        signals.append(prof@P*flux[j])
        sigmas.append(np.median(abs(blank[:,j][:,inner]@P))*1.4826)
    return np.array(projs),np.array(signals),np.array(sigmas),np.stack([dx,dy],axis=1)
def run(key,rs):
    target,lib,flux,blank=inputs(key,rs)
    print(key,len(blank))
    for drop in range(5):
        P,H,scale,vec=projection(np.delete(lib,drop,axis=1),flux,blank)
        def test(cube):
            f=cube[:,:,inner]
            v=(f@np.eye(f.shape[-1]))/scale[None,:,None]
            z=(H/scale[:,None,None]).transpose(1,0,2).reshape(len(vec),-1)
            coeff=v.reshape(len(v),-1)@z.T
            d=(z*z).sum(axis=1)
            gain=coeff/np.sqrt(d)
            h=gain.argmax(axis=1)
            return gain.max(axis=1),h,coeff[np.arange(len(v)),h]/d[h]
        obs,h,q=test(target[None])
        # Blank-sky noise plus an independently held out stellar PSF.
        control=lib[:,drop]*flux[:,None,None]
        null=test(blank+control)[0]
        print('ref',drop,'score',round(obs[0],2),'dxdy',np.round(vec[h[0]],2),'ratio',round(q[0],3),'tail',int(sum(null>=obs[0])),len(null),'95pct',round(np.quantile(null,.95),2),flush=True)
        rng=np.random.default_rng(2009+drop)
        ids=rng.choice(np.flatnonzero(np.isclose(np.linalg.norm(vec,axis=1),2)),len(blank))
        shift=vec[ids]
        sim=np.empty_like(blank)
        for j,c in enumerate(control):
            sim[:,j]=ndi.map_coordinates(c,[Y+10-shift[:,1,None,None],X+10-shift[:,0,None,None]],order=3)
        level=.12
        trial,ix,q=test(blank+(control+level*sim)/(1+level))
        found=(trial>np.quantile(null,.95))&(np.linalg.norm(vec[ix]-shift,axis=1)<1)
        print('recover',int(found.sum()),len(found),flush=True)
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]=='J' and key[0].startswith('2009'):run(key,rs)
