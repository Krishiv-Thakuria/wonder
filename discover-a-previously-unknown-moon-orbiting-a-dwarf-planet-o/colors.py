"""Compare contrast in two spectral windows with independently fitted primary profiles."""
from nt_inject import *
windows=[(2.91,3.05),(3.4,3.65)]
def fit(m,dx,dy):
    f=frame(m)
    y,x=np.mgrid[-7:8,-7:8]
    use=np.isfinite(f)&(np.hypot(x,y)<=6)
    def err(p):
        u,v,h,s,t,r,b,q=p
        def star(i,j):
            X=(x-u-i)/s;Y=(y-v-j)/t
            return np.exp(-.5*(X*X+Y*Y-2*r*X*Y)/(1-r*r))
        return (b+h*(star(0,0)+q*star(dx,dy))-f)[use]
    p=least_squares(err,[0,0,1,.8,.8,0,0,.15],bounds=([-1,-1,.1,.35,.35,-.65,-.1,-.5],[1,1,3,2,2,.65,.1,1]),loss='soft_l1',f_scale=.025)
    return p.x[-1]
def sample():
    for j,o in enumerate(products):
        for path in [cache/(o+'.npz'),*sorted(cache.glob(['jw02418124*','jw04627002*'][j]+'_nrs1.npz'))]:
            a,w=data(path)
            m=[image(a,w,*win) for win in windows]
            dx,dy=[(.245,-2.405),(-.737,2.016)][j]
            true=np.array([fit(v,dx,dy) for v in m])
            orth=np.array([fit(v,-dy,dx) for v in m])
            free=np.array([constrained(v)[:3] for v in m])
            print('NT33',path.stem,np.round([*true,true[0]-true[1],*orth],4),'free',np.round(free.flatten(),3),flush=True)
    for name,path,bb in controls():
        a,w=data(path)
        m=[image(a,w,*win) for win in windows]
        y,x=np.mgrid[-7:8,-7:8]
        stack=[np.pad(frame(v),5) for v in m]
        t=[np.nan_to_num(v)*np.pad(np.clip(5-np.hypot(x,y),0,1),5) for v in stack]
        out=[]
        for ang in np.arange(36)*np.pi/18:
            r=2.4 if w[0]<1 else 2.15
            dx,dy=r*np.cos(ang),r*np.sin(ang)
            est=[fit(v+.16*ndi.shift(p,(dy,dx),order=3),dx,dy) for v,p in zip(stack,t)]
            out.append(est[0]-est[1])
        print('control',name,'range',np.round(np.percentile(out,[0,50,100]),4),flush=True)
if __name__=='__main__':sample()
