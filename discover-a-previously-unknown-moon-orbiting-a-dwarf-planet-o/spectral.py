"""Look for persistent off-axis peaks in four disjoint wavelength slices."""
from prism import *
from ifu import readcube,bands
from scipy import ndimage as ndi
from scipy.optimize import least_squares
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
K=11
Y,X=np.mgrid[-K:K+1,-K:K+1]
R=np.hypot(X,Y)
def stamp(path):
    if path.suffix=='.fits':im,w=readcube(path)
    else:
        z=np.load(path);im=z['img'].astype(float);w=z['wave']
        im[z['bad']]=np.nan
    b=np.stack([np.nanmedian(im[(w>=l)&(w<h)],axis=0) for l,h in bands[:4]])
    med=np.nanmedian(b,axis=0)
    if not np.isfinite(med).any():return
    j,i=np.unravel_index(np.nanargmax(ndi.gaussian_filter(np.nan_to_num(med),.6)),med.shape)
    if min(i,j,med.shape[0]-j-1,med.shape[1]-i-1)<K:return
    b=b[:,j-K:j+K+1,i-K:i+K+1]
    b-=np.nanmedian(b[:,R>7],axis=1)[:,None,None]
    pos=[];imgs=[]
    for a in b:
        noise=np.nanmedian(abs(a[R>7]))*1.4826
        if not a[K,K]>15*noise:return
        use=(R<=3)&np.isfinite(a)
        def err(p):
            dx,dy,h,sx,sy=p
            return (h*np.exp(-.5*(((X-dx)/sx)**2+((Y-dy)/sy)**2))-a)[use]
        fit=least_squares(err,[0,0,a[K,K],.8,.8],bounds=([-1,-1,0,.3,.3],[1,1,np.inf,2,2]))
        dx,dy,h,sx,sy=fit.x
        pos.append([dx,dy,sx,sy])
        coords=[Y+K+dy,X+K+dx]
        shifted=ndi.map_coordinates(np.nan_to_num(a),coords,order=1,cval=np.nan)
        shifted[ndi.map_coordinates(np.isfinite(a).astype(float),coords,order=1)<.99]=np.nan
        imgs.append(shifted/np.nansum(a[R<=3]))
    return np.array(imgs),np.array(pos)
def library(pairs):
    for name,o in pairs:
        path=file(name,o)
        if not path.exists():continue
        try:d=stamp(path)
        except ValueError:d=None
        if d is None:print('excluded',name,o);continue
        yield name,o,d[0],d[1]
def search(cat):
    for name,o,b,pos in cat:
        other=np.stack([a for n,_,a,_ in cat if n!=name])
        ref=np.nanmedian(other,axis=0)
        res=b-ref
        z=[]
        for a in res:
            m=np.isfinite(a)
            smooth=ndi.gaussian_filter(np.nan_to_num(a),.6)
            a=smooth-ndi.gaussian_filter(smooth,1.8)
            # Empirical scatter per band depends on separation.
            s=np.zeros_like(a)
            for ring in range(2,11):
                region=m&(abs(R-ring)<1.1)
                if region.sum()<12:continue
                dev=1.4826*np.median(abs(a[region]-np.median(a[region])))
                s[abs(R-ring)<.5]=max(dev,1e-9)
            z.append(np.where(m&(s>0),a/np.maximum(s,1e-9),-99))
        z=np.array(z)
        q=np.sort(z,axis=0)
        total=(q[0]+q[1]+q[2])/np.sqrt(3)
        total[(R<3)|(R>9)]=-np.inf
        j,i=np.unravel_index(total.argmax(),total.shape)
        print('peak',name,o[8:12],round(float(total[j,i]),2),i-K,j-K,np.round(z[:,j,i],1),np.round(np.mean(pos[:,2:],axis=0),3))
if __name__=='__main__':search(list(library(inventory())))
