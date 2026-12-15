"""Extract an odd (source minus reflected) spectrum, using fixed sky apertures."""
from epochs import *
def extract(o):
    a,w,h=loadobs(o)
    p=analyze(image(a,w,3.4,4.1))
    print(o,'center',p[:2],p[3:5],h['MJD-AVG'],h['PC1_1'],h['PC2_2'])
    # Fixed direction throughout each cube; center from 3.4 to 4.1 microns.
    y,x=np.indices(a.shape[1:])
    x=x-p[0];y=y-p[1]
    dx,dy=p[3:5]*2.6/p[5]
    a=a-np.nanmedian(a[:,(np.hypot(x,y)>6)&(np.hypot(x,y)<10)],axis=1)[:,None,None]
    def spec(u,v,s=.65):
        k=np.exp(-.5*((x-u)**2+(y-v)**2)/s**2)
        k[np.hypot(x-u,y-v)>2]=0
        den=np.sum(np.isfinite(a)*k,axis=(1,2))
        return np.nansum(a*k,axis=(1,2))/np.where(den>0,den,np.nan)
    return w,np.column_stack([spec(0,0),spec(dx,dy)-spec(-dx,-dy),spec(-dy,dx)-spec(dy,-dx),spec(-dx,-dy)])
def show(o):
    w,a=extract(o)
    for l in np.arange(.7 if w[0]<1 else 2.9,5.2,.1):
        z=a[(w>=l)&(w<l+.1)]
        m=np.nanmedian(z,axis=0)
        print(round(l,2),np.round(m,3),np.round(m[1:]/m[0],3))
if __name__=='__main__':
    for o in products:show(o)
