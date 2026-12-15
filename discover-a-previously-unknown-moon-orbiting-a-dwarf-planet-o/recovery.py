"""Blind peak recovery in both passbands. Deterministic injection grid."""
from search import *
import sys
def test(z):
    both=combine(z)
    valid=np.minimum(combine(z[:3]),combine(z[3:]))>=3
    return [(v,x,y) for v,x,y in peaks(both,7,35) if v>=6 and valid[39+y,39+x]]
def trial(m):
    raw=np.array([e[3] for e in m])
    z=np.array([e[2] for e in m])
    print('uninjected',test(z),flush=True)
    # Translate the real primary core, taper at 5 pixels. No added Poisson draw.
    y,x=np.mgrid[-39:40,-39:40]
    d=np.hypot(x,y)
    cores=(raw-np.median(raw[:,d>20],axis=1)[:,None,None])*np.clip(5-d,0,1)
    for rad in (8,12,20,30):
        for dm in (3,4,5,6,7):
            count=0
            for ang in (np.arange(32)+.37)*np.pi/16:
                u,v=np.rint(rad*np.array([np.cos(ang),np.sin(ang)])).astype(int)
                sims=raw+np.roll(cores,(v,u),axis=(1,2))*10**(-.4*dm)
                found=test(np.array([score(a) for a in sims]))
                count+=int(any(np.hypot(i-u,j-v)<=1.5 for _,i,j in found))
            print(rad,dm,count,32,flush=True)
if __name__=='__main__':
    for key,rs in group(['2015RR245']).items():
        m=maps(rs)
        assert len(m)==6
        print(key,flush=True)
        trial(m)
