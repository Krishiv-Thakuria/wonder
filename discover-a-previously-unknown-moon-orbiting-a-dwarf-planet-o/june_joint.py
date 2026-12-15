"""Single search across the three deep June sequences using shared sky tracks."""
from ice import *
import sys
refs=np.array([[-218,-122],[-149,-48],[210,-33],[-259,-161],[-68,-218],[19,59]])
Y,X=np.mgrid[-8:9,-8:9]
R=np.hypot(X,Y)
def stack(key,rs,sky):
    a,p,t=align(key,rs) if key[1]=='J' else extras(key,rs)
    # Adopt a single empirical target offset on the nominal track.
    c=np.median([peak(im,*(e+coords[key[0]]))[:2]-e for im,e in zip(a,p+t)],axis=0)
    print(key,'offset',c,flush=True)
    stamps=0.;lib=0.
    for im,e,d in zip(a,p,t):
        xy=e+d+np.vstack([c,sky])
        stamps=stamps+ndi.map_coordinates(im,[Y+xy[:,1,None,None],X+xy[:,0,None,None]],order=3,prefilter=False)
        stars0=[peak(im,*(e+r)) for r in refs]
        lib=lib+np.array([ndi.map_coordinates(im,[Y+v,X+u],order=3,prefilter=False)/amp for u,v,amp,*_ in stars0])
    return stamps/len(a),lib/len(a)
def build():
    rng=np.random.default_rng(241809)
    sky=rng.uniform(-245,245,(8192,2))
    cubes=[];psf=[]
    for key,rs in groups().items():
        if key[0]=='2009-06-24' and len(rs)>=12:
            b,l=stack(key,rs,sky)
            cubes.append(b)
            psf.append(l)
    cubes=np.array(cubes)
    assert len(cubes)==3
    # Exclude bright contaminants at the same translated locations in all bands.
    cube=cubes[:,1:]
    sig=np.median(abs(cube),axis=(1,2,3))*1.4826
    keep=np.max(abs(cube)/sig[:,None,None,None],axis=(0,2,3))<8
    print('retained sky offsets',keep.sum(),flush=True)
    np.savez(cache/'joint09.npz',obs=cubes[:,0],lib=psf,blank=cube[:,keep][:,:4096])
def normalize(x):
    y=x-np.median(x[...,R>6],axis=-1)[...,None,None]
    return y/np.sum(y[...,R<4],axis=-1)[...,None,None]
def center(cube):
    # Recentering via Gaussian-weighted centroid, same for each experiment.
    u=np.zeros(len(cube));v=u.copy()
    bg=np.median(cube[:,R>6],axis=1)[:,None,None]
    for k in range(5):
        wt=(cube-bg)*np.exp(-((X-u[:,None,None])**2+(Y-v[:,None,None])**2)/8)
        u=(wt*X).sum(axis=(1,2))/wt.sum(axis=(1,2))
        v=(wt*Y).sum(axis=(1,2))/wt.sum(axis=(1,2))
    # Interpolate each image separately along spatial axes only.
    return np.array([ndi.shift(m,(-y,-x),order=3) for m,x,y in zip(cube,u,v)])
def search(drop,obs,lib,blank,mode):
    r,t=np.meshgrid(np.arange(1.25,3.76,.25),np.arange(0,360,5)*np.pi/180)
    dx,dy=(r*np.cos(t)).ravel(),(r*np.sin(t)).ravel()
    use=R<=6
    def form(f):
        if mode=='odd':f=(f-f[...,::-1,::-1])/2
        return f[...,use]
    z=0.;weight=0.
    n=blank.shape[1]
    for raw,stars0,noise in zip(obs,lib,blank):
        stars0=normalize(center(stars0))
        ref=np.median(np.delete(stars0,drop,axis=0),axis=0)
        flux=np.sum((raw-np.median(raw[R>6]))[R<4])
        src=stars0[drop]*flux
        pair=(src+.12*ndi.shift(src,(-2.,.5),order=3))/1.12
        trials=np.concatenate([raw[None],noise+src,noise+pair])
        values=form(center(trials))
        gy,gx=np.gradient(ref)
        columns=[ref,gx,gy,X,Y]
        if mode!='odd':columns.append(np.ones_like(X))
        if mode=='shape':columns.extend([np.gradient(gx,axis=1),np.gradient(gy,axis=0),np.gradient(gy,axis=1)])
        q=np.linalg.qr(form(np.array(columns)).T)[0]
        model=form(ndi.map_coordinates(ref,[Y+8-dy[:,None,None],X+8-dx[:,None,None]],order=3))*flux
        proj=model-(model@q)@q.T
        var=(1.4826*np.median(abs(noise[:,use])))**2
        z+=values@proj.T/var
        weight+=(proj*proj).sum(axis=1)/var
    score=z/np.sqrt(weight)
    j=score.argmax(axis=1)
    m=score.max(axis=1)
    false=m[1:n+1]
    good=(m[n+1:]>np.quantile(false,.95))&(np.hypot(dx[j[n+1:]]-.5,dy[j[n+1:]]+2)<1)
    b=j[0]
    print(mode,drop,'E N mas, q, score',np.round([-116.4*dx[b],116.5*dy[b],z[0,b]/weight[b],m[0]],4),
          'exceed',sum(false>=m[0]),'recover',good.sum(),'of',n,flush=True)
if __name__=='__main__':
    if not (cache/'joint09.npz').exists():build()
    data=np.load(cache/'joint09.npz')
    for mode in ['plain','shape','odd']:
        for j in range(6):search(j,data['obs'],data['lib'],data['blank'],mode)
