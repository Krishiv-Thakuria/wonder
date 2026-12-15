"""Inject close pairs into real NIRSpec controls at random position angles."""
from nt_motion import *
from asymmetry import data
def controls():
    for n,o in cubes():
        if n!='2004PF115':yield n,file(n,o),(.9,2.4)
    for path in sorted(cache.glob('jw04627-o00[45]*.npz')):
        yield path.stem,path,(3.35,4.95)
def run(n):
    rng=np.random.default_rng(2404627)
    for name,path,bb in controls():
        a,w=data(path)
        im=image(a,w,*bb)
        v=frame(im)
        # Work at native sampling, remove the pedestal and taper the source stamp.
        y,x=np.mgrid[-7:8,-7:8]
        template=np.nan_to_num(v)*np.clip(5-np.hypot(x,y),0,1)
        v=np.pad(v,5)
        print('control',name,constrained(v),flush=True)
        for j in range(n):
            q=rng.uniform(.07,.22)
            r=rng.uniform(1.95,2.85)
            theta=rng.uniform(0,2*np.pi)
            dx,dy=r*np.cos(theta),r*np.sin(theta)
            sim=v+q*ndi.shift(np.pad(template,5),(dy,dx),order=3)
            out=constrained(sim)
            print('trial',name,j,*np.round([q,-100*dx,100*dy,*out[:3]],5),flush=True)
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
