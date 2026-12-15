"""How much motion would we fit to a stationary secondary in GO 4627?"""
from nt_motion import *
import sys
def get(visit):
    paths=sorted(cache.glob(f'jw0462700{visit}*_nrs1.npz'))
    assert len(paths)==4
    for path in paths:
        a,w,h=loadobs(path.stem)
        yield np.pad(frame(image(a,w,3.35,4.95)),5)
def run(n):
    rng=np.random.default_rng(923114)
    for k in [4,5]:
        stack=list(get(k))
        y,x=np.mgrid[-12:13,-12:13]
        templates=[np.nan_to_num(v)*np.clip(5-np.hypot(x,y),0,1) for v in stack]
        for j in range(n):
            # Draw near the association measurement, same true location for each dither.
            e,b,q=rng.uniform([.45,1.8,.13],[1.,2.35,.23])
            fits=[constrained(v+q*ndi.shift(t,(b,-e),order=3))[:3] for v,t in zip(stack,templates)]
            print(k,j,*np.round([100*e,100*b,q,*np.ravel(fits)],5),flush=True)
def report(path):
    obs=np.array([constrained(v)[:3] for v in get(2)])
    print('NT33',obs)
    delta=obs[-1,:2]-obs[0,:2]
    a=np.loadtxt(path)
    for k in [4,5]:
        m=a[a[:,0]==k]
        residual=m[:,5:].reshape(-1,4,3)-m[:,None,2:5]
        ok=(np.linalg.norm(residual[:,:,:2],axis=-1)<100).all(axis=1)
        print(k,'localized in all four',ok.sum(),'of',len(m))
        r=residual[ok,:,:2]
        d=r[:,-1]-r[:,0]
        print('median bias by dither',np.round(np.median(r,axis=0),1))
        print('first to last, 5/50/95 percentiles',np.round(np.percentile(d,[5,50,95],axis=0),1))
        print('drift >= NT33',sum(np.linalg.norm(d,axis=1)>=np.linalg.norm(delta)),len(d))
if __name__=='__main__':
    if sys.argv[1]=='report':report(sys.argv[2])
    else:run(int(sys.argv[1]))
