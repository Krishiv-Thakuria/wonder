"""A model-light check for off-axis light via diametrically opposite samples."""
from epochs import *
from nt_motion import frame
def data(path):
    if path.suffix=='.fits':return readcube(path)
    v,w,h=loadobs(path.stem)
    return v,w
def offsets(a):
    f=frame(a)
    y,x=np.mgrid[-7:8,-7:8]
    good=(np.hypot(x,y)<=2.0)&np.isfinite(f)
    def err(p):
        u,v,h,s,t,r=p
        X=(x-u)/s;Y=(y-v)/t
        m=h*np.exp(-.5*(X*X+Y*Y-2*r*X*Y)/(1-r*r))
        return (m-f)[good]
    u,v,h,s,t,r=least_squares(err,[0,0,1,.8,.8,0],bounds=([-1,-1,.1,.3,.3,-.6],[1,1,3,2,2,.6])).x
    th=np.deg2rad(np.arange(360))
    rad=np.arange(2.3,3.31,.2)[:,None]
    val=ndi.map_coordinates(f,[7+v+rad*np.cos(th),7+u-rad*np.sin(th)],order=1)
    return np.nanmean(val-np.roll(val,180,axis=1),axis=0)
def measure(path,bb):
    a,w=data(path)
    r=np.array([offsets(image(a,w,lo,hi)) for lo,hi in bb])
    q=np.nanmedian(r,axis=0)
    i=np.nanargmax(q)
    return i,q[i],r[:,i]
if __name__=='__main__':
    for name,o in inventory():
        path=file(name,o)
        if path.exists():
            try:i,b,r=measure(path,bands[:4])
            except (ValueError,IndexError):print('exclude',name,o);continue
            print('prism',name,o,i,round(b,4),np.round(r,3),flush=True)
    for path in sorted(cache.glob('jw04627-o*.npz')):
        i,b,r=measure(path,[(3.35,3.65),(3.65,3.95),(3.95,4.2),(4.4,4.9)])
        print('grating',path.stem,i,round(b,4),np.round(r,3))
