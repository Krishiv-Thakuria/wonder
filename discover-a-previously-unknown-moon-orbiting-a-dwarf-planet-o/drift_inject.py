"""Recovery and self-subtraction calibration on the 2010 Haumea medians."""
from drift import *
def test(n):
    d=np.load('deep.npz')
    t,cd,v=d['t'],d['cd'],d['v']
    u,bank=tracks(17,t,cd)
    rng=np.random.default_rng(20100628)
    # Continuous random placement by rotating retained tracks. Only a small
    # nonorthogonality of the detector axes is ignored in this stress test.
    for j in range(n):
        k=rng.integers(len(bank))
        ang=rng.uniform(0,2*np.pi)
        xy=bank[k]@np.array([[np.cos(ang),np.sin(ang)],[-np.sin(ang),np.cos(ang)]])
        delta=np.sqrt(np.sum((bank-xy)**2,axis=(1,2))/10)
        psf=np.array([ndi.shift(a*np.clip(5-R,0,1),p[::-1],order=3) for p,a in zip(xy,v)])
        for dm in (6,7,8,9,10):
            z=residual(v+psf*10**(-.4*dm))
            vals=np.stack([ndi.map_coordinates(a,[K+p[:,1],K+p[:,0]],order=1) for a,p in zip(z,bank.transpose(1,0,2))],axis=1)
            vals=np.clip(vals,-4,4)
            sig=(vals.sum(axis=1)-vals.max(axis=1))/3
            h=sig.argmax()
            print('trial',j,dm,round(u[k,0]*11500+9500),round(np.mean(np.linalg.norm(xy,axis=1)),3),round(delta.min(),3),round(delta[h],3),round(sig[h],4),flush=True)
if __name__=='__main__':test(int(sys.argv[1]))
