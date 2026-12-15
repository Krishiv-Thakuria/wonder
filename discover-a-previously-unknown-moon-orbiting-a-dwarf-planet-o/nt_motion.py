"""Exposure-level co-motion and mirror-aperture tests."""
from epochs import *
def frame(a):
    y,x=np.indices(a.shape)
    s=ndi.gaussian_filter(np.nan_to_num(a),.55)
    j,i=np.unravel_index(np.where(np.hypot(y-len(a)//2,x-a.shape[1]//2)<7,s,-np.inf).argmax(),a.shape)
    f=a[j-7:j+8,i-7:i+8]
    f=f-np.nanmedian(f)
    return f/np.nanmax(f)
def constrained(a,shape='gauss'):
    f=frame(a)
    y,x=np.mgrid[-7:8,-7:8]
    use=np.isfinite(f)&(np.hypot(x,y)<=6)
    def err(p):
        u,v,h,s,t,r,b,q,dx,dy=p
        def star(i,j):
            X=(x-u-i)/s;Y=(y-v-j)/t
            d=(X*X+Y*Y-2*r*X*Y)/(1-r*r)
            return np.exp(-.5*d) if shape=='gauss' else (1+d/5)**(-3.)
        return (b+h*(star(0,0)+q*star(dx,dy))-f)[use]
    def fit(p):
        return least_squares(err,p,bounds=([-1,-1,.1,.35,.35,-.65,-.1,0,-4,-4],[1,1,3,2,2,.65,.1,.8,4,4]),loss='soft_l1',f_scale=.025)
    # Blind directions, excluding solutions inside 1.65 pixels at ranking time.
    fits=[fit([0,0,1,.8,.8,0,0,.12,2.65*np.cos(t),2.65*np.sin(t)]) for t in np.arange(16)*np.pi/8]
    fits=[p for p in fits if 1.65<np.linalg.norm(p.x[-2:])<4]
    if not fits:return np.full(6,np.nan)
    p=min(fits,key=lambda p:p.cost)
    u,v,h,s,t,r,b,q,dx,dy=p.x
    # Compare flux at 2.8 pixels in fitted direction with reflected location.
    du,dv=np.array([dx,dy])*2.8/np.hypot(dx,dy)
    c=ndi.map_coordinates(f,[[7+v+dv,7+v-dv],[7+u+du,7+u-du]],order=1)
    return np.array([-100*dx,100*dy,q,*c,p.cost])
def check(prefix):
    out=[];loc=[]
    for path in sorted(cache.glob(prefix+'*_nrs1.npz')):
        a,w,h=loadobs(path.stem)
        m=image(a,w,.9,2.4) if w[0]<1 else image(a,w,3.35,4.95)
        loc.append([h['MT_RA'],h['MT_DEC']])
        v=constrained(m)
        print(path.stem,np.round(v,4),np.round(constrained(m,'moffat')[:3],4))
        out.append(v[:2])
    if len(out)>1:
        off=(np.array(loc)-loc[0])*3600000
        off[:,0]*=np.cos(np.deg2rad(loc[0][1]))
        print('background prediction wrt first (mas)',np.round(-off,1))
        print('measured differences (mas)',np.round(np.array(out)-out[0],1))
if __name__=='__main__':
    check('jw02418124')
    check('jw04627002')
