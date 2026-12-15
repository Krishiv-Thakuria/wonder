"""Blind native-grid simulations using real stellar PSFs and actual background tracks."""
from gemtest import *
# In these simulations, independently center every trial on the noisy single peak,
# just as when constructing the observed stamps.
def recenter(raw):
    a=[]
    for f in raw:
        u,v=peak(f,10,10,k=7)[:2]
        a.append(cut(f,[u,v]))
    return np.array(a)
def trials(key,rs,n):
    target,lib,flux,blank=inputs(key,rs)
    # Use the same spline smoothing on noise, model and target in this comparison.
    target=recenter(target)
    lib=np.array([[normalized(recenter([p])[0]) for p in c] for c in lib])
    for drop in range(5):
        # Raw stellar control before the extra interpolation above.
        raw=inputs(key,rs)[1][:,drop]*flux[:,None,None]
        P,H,scale,vec=projection(np.delete(lib,drop,axis=1),flux,blank)
        H=H/scale[:,None,None]
        d=(H*H).sum(axis=(0,2))
        def test(f):
            amp=np.einsum('ki,kji->j',f[:,inner]/scale[:,None],H)
            stat=amp/np.sqrt(d)
            h=stat.argmax()
            return np.r_[stat[h],vec[h],amp[h]/d[h]]
        obs=test(target)
        print('data',key[0],drop,*np.round(obs,4),flush=True)
        rng=np.random.default_rng(106+drop)
        for j in range(n):
            sky=blank[j]
            a=test(recenter(raw+sky))
            # Positive controls have the measured June direction and contrast.
            inj=.10*ndi.shift(raw,(0,-2.4,.8),order=3)
            b=test(recenter((raw+inj)/1.10+sky))
            print('sim',key[0],drop,j,*np.round(np.r_[a,b],5),flush=True)
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]=='J' and key[0].startswith('2009'):trials(key,rs,int(sys.argv[1]))
