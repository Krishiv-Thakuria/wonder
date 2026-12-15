"""Check if the center of light moves toward the candidate near three microns."""
from asymmetry import *
windows=[(2.91,3.05),(3.4,3.65)]
def centroid(a,center,width):
    y,x=np.indices(a.shape)
    x,y=x-center[0],y-center[1]
    r=np.hypot(x,y)
    sky=np.nanmedian(a[(r>6)&(r<9)])
    weight=np.exp(-.5*(r/width)**2)*(r<=5)
    z=np.nan_to_num(a-sky)*weight
    return np.array([np.sum(z*x),np.sum(z*y)])/z.sum()
def measure_center(path):
    a,w=data(path)
    lo,hi=[image(a,w,*bb) for bb in windows]
    y,x=np.indices(hi.shape)
    r=np.hypot(x-hi.shape[1]//2,y-len(hi)//2)
    origins=[]
    for m in [lo,hi]:
        j,i=np.unravel_index(ndi.gaussian_filter(np.nan_to_num(m),.6).argmax(),m.shape)
        if r[j,i]>=6:return
        d=np.hypot(x-i,y-j)
        v=(m-np.nanmedian(m[(d>6)&(d<=9)]))
        if not np.all(np.isfinite(v[d<=5])):return
        if not np.nanmax(v[d<=2])>40*1.4826*np.nanmedian(abs(v[(d>5)&(d<=8)])):return
        origins.append([i,j])
    c=np.array(origins[1],float)
    for _ in range(5):c+=centroid(hi,c,1.2)
    return np.array([(centroid(lo,c,s)-centroid(hi,c,s))*[-100,100] for s in [1.5,2.5,4.]])
def run():
    for n,o in inventory():
        out=measure_center(file(n,o))
        if out is None:print('exclude',n);continue
        print('prism',n,*np.round(out.flatten(),3),round(np.linalg.norm(out[1]),3))
    for path in sorted(cache.glob('jw04627-o*.npz')):
        out=measure_center(path)
        if out is None:print('exclude',path.stem);continue
        print('grating',path.stem,*np.round(out.flatten(),3),round(np.linalg.norm(out[1]),3))
    for pat in ['jw02418124','jw04627002']:
        for path in sorted(cache.glob(pat+'*_nrs1.npz')):
            out=measure_center(path)
            if out is None:print('exclude',path.stem);continue
            print('exposure',path.stem,*np.round(out.flatten(),3),round(np.linalg.norm(out[1]),3))
if __name__=='__main__':run()
