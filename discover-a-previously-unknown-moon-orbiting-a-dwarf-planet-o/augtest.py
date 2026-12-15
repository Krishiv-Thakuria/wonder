"""Forced photometry of the predicted wide branch in August 2009 J images."""
from groundfit import *
import sys
Y,X=np.mgrid[-17:18,-17:18]
use=np.hypot(X,Y)<16
def cut(im,u,v):
    return ndi.map_coordinates(im,[Y+v,X+u],order=3,prefilter=False)
def inputs(key,rs):
    a,p,tr=align(key,rs)
    # Discard blends inside the wide aperture. The fifth brightest star
    # has another source brighter than itself near the edge.
    st=[]
    for star in stars(a,p)[:12]:
        _,x,y=star
        arr=[]
        for im,c in zip(a,p):
            u,v,h=peak(im,*(c+[x,y]))[:3]
            b=cut(im,u,v)
            arr.append((b-np.median(b[~use]))/h)
        outer=np.median(arr,axis=0)[(np.hypot(X,Y)>6)&use]
        print('reference',star,round(float(outer.max()),3))
        if outer.max()<.1:st.append(star)
        if len(st)==5:break
    assert len(st)==5
    rng=np.random.default_rng(20090806)
    loc=rng.uniform(-230,230,(1600,2))
    targ=[];lib=[];blanks=[]
    for im,c,t in zip(a,p,tr):
        u,v,h=peak(im,*(c+t+coords[key[0]]))[:3]
        targ.append(cut(im,u,v))
        refs=[]
        for _,x,y in st:
            i,j,g=peak(im,*(c+[x,y]))[:3]
            b=cut(im,i,j)
            refs.append((b-np.median(b[~use]))*h/g)
        lib.append(refs)
        blanks.append(ndi.map_coordinates(im,[Y[use]+c[1]+t[1]+loc[:,1,None],X[use]+c[0]+t[0]+loc[:,0,None]],order=3,prefilter=False))
    blanks=np.array(blanks).transpose(1,0,2)
    scale=1.4826*np.median(abs(blanks),axis=(0,2))
    good=(np.abs(blanks)/scale[None,:,None]).max(axis=(1,2))<10
    return np.array(targ)[:,use],np.array(lib),blanks[good][:1024],scale
def measure(solutions):
    a=np.loadtxt(solutions)
    q=(a[:,6]<.1)&(a[:,7]>0)
    coords0=np.vstack(([-985.25,-278.49],a[q,8:]))*[-.00858945,.00858794]
    for key,rs in groups().items():
        if key[:2]==('2009-08-06','J'):targ,lib,noise,scale=inputs(key,rs)
    print('positions',len(coords0),'blank tracks',len(noise),flush=True)
    for omit in range(5):
        ref=np.median(np.delete(lib,omit,axis=1),axis=1)
        H=[];J=[]
        for j,b in enumerate(ref):
            gy,gx=np.gradient(b)
            Q=np.linalg.qr(np.stack([b,gy,gx,X,Y,np.ones_like(X)])[:,use].T)[0]
            def model(psf):
                return ndi.map_coordinates(psf,[Y[use]+17-coords0[:,1,None],X[use]+17-coords0[:,0,None]],order=3)
            z=model(b)
            H.append((z-(z@Q)@Q.T)/scale[j]**2)
            J.append(model(lib[j,omit]))
        H=np.stack(H,axis=1)
        norm=np.sum((H*scale[None,:,None])**2,axis=(1,2))
        W=(H/norm[:,None,None]).reshape(len(norm),-1)
        off=lib[:,omit][:,use]
        obs=W@targ.ravel()
        base=W@off.ravel()
        response=(W*np.stack(J,axis=1).reshape(W.shape)).sum(axis=1)
        null=noise.reshape(len(noise),-1)@W.T+base
        for q0 in [.05,.08,.10]:
            sim=null+q0*response
            tail=(sim<=obs).sum(axis=0)
            print(omit,q0,'central estimate',round(obs[0],4),'sim median',round(np.median(sim[:,0]),4),'<=obs',tail[0],
                'range measured',np.round([min(obs),max(obs)],4),'range lower tail',min(tail),max(tail),flush=True)
if __name__=='__main__':measure(sys.argv[1])
