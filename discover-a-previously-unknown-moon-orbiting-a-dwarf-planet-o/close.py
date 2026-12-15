"""Exploratory compact-binary fits against empirical PSFs for GO 18010."""
from snapshot import *
from scipy.optimize import least_squares
known=set('2003QW90 2004PF115 2010HE79 2013HU156 2014CO23 2014GX53 2014JR80'.split())
def psf(cat):
    cube=np.array([f/scale[:,None,None] for name,f,scale,cd,pars in cat if name not in known])
    return np.median(cube,axis=(0,1))
def closefit(f,scale,ref):
    # Align a common template and fit a shifted second component.
    a=np.median(f/scale[:,None,None],axis=0)
    box=np.s_[k-9:k+10,k-9:k+10]
    target=a[box]
    gy,gx=np.mgrid[-9:10,-9:10]
    core=ref[k-23:k+24,k-23:k+24]
    spline=ndi.spline_filter(core,order=3)
    def model(u,v):
        return ndi.map_coordinates(spline,[gy+23-v,gx+23-u],order=3,prefilter=False)
    # Empirical mismatch floor grows toward the core.
    noise=np.sqrt((.04*np.maximum(target,0))**2+np.maximum(target,0)/np.mean(scale)/3+(7/np.mean(scale))**2)
    def residual(p):
        h,u,v=p[:3]
        m=h*model(u,v)
        if len(p)>3:
            q,dx,dy=p[3:]
            m+=q*model(u+dx,v+dy)
        return ((target-m)/noise).ravel()
    opt=dict(loss='soft_l1',f_scale=2,max_nfev=70)
    single=least_squares(residual,[1.,0,0],**opt)
    best=None
    for r in (1.5,3.5,6.5):
        for theta in np.arange(12)*np.pi/6:
            p=[.8,0,0,.15,r*np.cos(theta),r*np.sin(theta)]
            fit=least_squares(residual,p,bounds=([.2,-2,-2,0,-8,-8],[1.5,2,2,1.5,8,8]),**opt)
            if best is None or fit.cost<best.cost:best=fit
    h,u,v,q,dx,dy=best.x
    return single.cost-best.cost,q/h,dx,dy,single.cost,best.cost
if __name__=='__main__':
    cat=list(catalog())
    ref=psf(cat)
    for name,f,scale,cd,pars in cat:
        gain,q,dx,dy,c,b=closefit(f,scale,ref)
        print('fit',name,'known' if name in known else 'screen','%.2f %.4f %.3f %.3f %.3f %.1f %.1f'%(gain,q,dx,dy,np.hypot(dx,dy),c,b),flush=True)
