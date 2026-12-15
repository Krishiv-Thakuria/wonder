"""Achromatic-pair test across the rest of the GO 2418 sample."""
from colors import *
def run(n):
    for name,o in inventory():
        if name=='2004NT33':continue
        a,w=data(file(name,o))
        stack=[]
        for win in windows:
            m=image(a,w,*win)
            y,x=np.indices(m.shape)
            r=np.hypot(x-m.shape[1]//2,y-len(m)//2)
            if np.nanargmax(ndi.gaussian_filter(np.nan_to_num(m),.6)) not in np.flatnonzero(r<6):break
            v=frame(m)
            yy,xx=np.mgrid[-7:8,-7:8]
            if v.shape!=(15,15) or not np.all(np.isfinite(v[np.hypot(xx,yy)<=4])):break
            if np.nanmedian(abs(v[np.hypot(xx,yy)>5]))*1.4826>.025:break
            stack.append(np.pad(v,5))
        if len(stack)!=2:
            print('excluded',name,flush=True)
            continue
        # Report the strength of any pre-existing secondary light.
        q=constrained(image(a,w,.9,2.4))[2]
        templates=[np.nan_to_num(v)*np.pad(np.clip(5-np.hypot(xx,yy),0,1),5) for v in stack]
        d=[]
        for th in np.arange(n)*2*np.pi/n:
            dx,dy=2.42*np.cos(th),2.42*np.sin(th)
            z=[fit(v+.16*ndi.shift(t,(dy,dx),order=3),dx,dy) for v,t in zip(stack,templates)]
            d.append(z[0]-z[1])
        print('control',name,round(q,3),*np.round(np.percentile(d,[0,50,100]),5),sum(np.array(d)>=.158),n,flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
