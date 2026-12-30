"""Deterministic checks for the fast transform, window edges and sign symmetry."""
import numpy as np
from scan import sums, windows, stats
from periodic import fold


def check_periods():
    rng=np.random.default_rng(316)
    # One synthetic eclipse every 43.25 bins with a gap in coverage.
    n=4800
    x=np.empty((n,2),dtype=np.float32)
    x[:,1]=2.
    x[:,0]=rng.normal(0,np.sqrt(2),size=n)
    x[(np.arange(n)-7)%43.25 < 2,0]+=4
    x[1200:1400]=0
    r=fold(x,30,90)
    peak=r[r[:,0,0].argmax(),0]
    assert abs(peak[1]-43.25)<0.04,peak
    x[:,0]*=-1
    assert np.allclose(fold(x,30,90),r[:,::-1])
    assert fold(np.zeros_like(x),30,90).max()==0


def check_dips():
    n,k=1000,8
    x=np.arange(n)
    good=np.ones(n,dtype=bool)
    good[500]=False
    b,a,ix=windows(x,good,k)
    assert not np.any((ix<=500)&(ix+2*a+k>500))
    x[760:]+=10
    b,a,ix=windows(x,good,k)
    assert not np.any((ix<760)&(ix+2*a+k>760))
    f=np.ones((2,n))
    f[:,300:308]-=.3
    v=np.full_like(f,.01**2)
    delta,sig,ref,imb,scale=stats(sums(f),sums(v),ix,k,b,a)
    j=np.argmax(delta[0])
    assert ix[j]+a==300 and np.isclose(delta[0,j],.3)
    assert np.isclose(sig[0,j],.01*np.sqrt(1/k+1/(2*b)))
    assert np.isclose(imb[0,j],0)


if __name__=='__main__':
    check_periods()
    check_dips()
    print('Passed timing, reflection, gaps, depth and noise tests.')
