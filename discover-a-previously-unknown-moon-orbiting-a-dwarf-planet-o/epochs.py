"""Minimal reproduction of the two association cubes for 2004 NT33."""
from nt import *
products=['jw02418-o124_t042_nirspec_prism-clear','jw04627-o002_t001_nirspec_g395m-f290lp']
def both():
    for o in products:
        download(('2004NT33',o))
        a,w,h=loadobs(o)
        for lo,hi in ([(.9,2.4),(3.4,4.1)] if w[0]<1 else [(3.4,4.1),(4.4,4.9)]):
            m=image(a,w,lo,hi)
            p=analyze(m)
            east,north=-100*p[3],100*p[4]
            print(o,lo,hi,'E,N,sep mas; PA deg; q',np.round([east,north,p[5]*100,np.rad2deg(np.arctan2(east,north))%360,p[2]],3),flush=True)
if __name__=='__main__':both()
