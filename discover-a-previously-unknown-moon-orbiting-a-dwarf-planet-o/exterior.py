"""Wide companion search with known satellite region excluded."""
from gong import *
from scipy.stats import qmc
from itertools import permutations
import sys
def paths(u,t,gm=116.8,au=87.4,amin=45000,amax=124000):
    a=amin+(amax-amin)*u[:,0,None]
    c=2*u[:,1,None]-1
    node=2*np.pi*u[:,2,None]
    M=2*np.pi*u[:,3,None]+(t-t[0])*86400*np.sqrt(gm/a**3)
    e=.35*u[:,4,None];arg=2*np.pi*u[:,5,None]
    E=M.copy()
    for _ in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(np.abs(E-e*np.sin(E)-M))<1e-9
    r=a*206264.806/(au*149597870.7)
    X=r*(np.cos(E)-e);Y=r*np.sqrt(1-e*e)*np.sin(E)
    x=X*np.cos(arg)-Y*np.sin(arg)
    y=c*(X*np.sin(arg)+Y*np.cos(arg))
    sn=np.sin(node);cs=np.cos(node)
    sky=np.stack([cs*x-sn*y,sn*x+cs*y],axis=-1)
    return sky,(a*(1-e))[:,0]
def sweep(n,s,cd,t,orders,cut=(.62,2.10,39000),params=()):
    sampler=qmc.Sobol(d=6,seed=225088)
    best=np.full(len(orders),-np.inf)
    total=0
    for block in range(2**(n-17)):
        u=sampler.random(2**17)
        sky,peri=paths(u,t,*params)
        d=np.linalg.norm(sky,axis=2)
        keep=(d.min(axis=1)>cut[0])&(d.max(axis=1)<cut[1])&(peri>cut[2])
        u,sky=u[keep],sky[keep]
        total+=len(u)
        tab=np.empty((len(t),len(t),len(u)),dtype='float32')
        for i,mat in enumerate(cd):
            uv=sky@np.linalg.inv(mat).T
            tab[i]=np.clip(ndi.map_coordinates(s[i],[k+uv[:,:,1],k+uv[:,:,0]],order=1),-4,5).T
        for j,order in enumerate(orders):
            acc=np.zeros(len(u),dtype='float32')
            mx=np.full_like(acc,-np.inf)
            for i,o in enumerate(order):
                acc+=tab[i,o]
                np.maximum(mx,tab[i,o],out=mx)
            z=acc-mx
            if z.max()>best[j]:
                best[j]=z.max()
                if j==0:
                    h=z.argmax()
                    print('lead',block,best[0]/np.sqrt(len(t)-1),u[h],sky[h],tab[np.arange(len(t)),np.arange(len(t)),h],flush=True)
        if (block+1)%4==0:print('progress',block+1,total,np.sum(best>=best[0]),flush=True)
    print('final',total,best[0]/np.sqrt(len(t)-1),np.sum(best>=best[0]),len(best),np.quantile(best/np.sqrt(len(t)-1),[.5,.95,.99,1]),flush=True)
if __name__=='__main__':
    s,cd,t=field(stacks())
    assert len(t)==7
    sweep(int(sys.argv[1]),s,cd,t,list(permutations(range(7))))
