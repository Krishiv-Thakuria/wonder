"""Test families compatible with a 2010 Haumea track against six follow-up visits."""
import numpy as np
from scipy import ndimage as ndi
from scipy.stats import qmc
from itertools import permutations
from haumea import assemble,basis,eph,K
from drift import tracks
import sys
def family(n):
    d=np.load('deep.npz')
    u,xy=tracks(21,d['t'],d['cd'])
    base=u[795398]; reference=xy[795398]
    del xy,u
    matrix=np.linalg.inv(d['cd'].mean(axis=0))*206264.806/(50.8514*149597870.7)
    sampler=qmc.Sobol(d=5,seed=201012243)
    center=np.mean(d['t'])
    for _ in range(2**(n-16)):
        p=sampler.random(2**16)
        u=base+(p[:,:4]-.5)*[.42,.32,.28,.28]
        c=u[:,1]*2-1
        node=u[:,2]*2*np.pi
        M=u[:,3]*2*np.pi
        a=9500+11500*u[:,0]
        gm=267.1*(.99+.02*p[:,4])
        speed=86400*np.sqrt(gm/a**3)
        phi=M[:,None]+speed[:,None]*(d['t']-center)
        x=a[:,None]*np.cos(phi);y=a[:,None]*np.sin(phi)*c[:,None]
        sn=np.sin(node[:,None]);cs=np.cos(node[:,None])
        xy=np.stack((cs*x-sn*y,sn*x+cs*y),axis=-1)@matrix.T
        err=np.sqrt(np.sum((xy-reference)**2,axis=(1,2))/len(d['t']))
        ok=(err<.65)&(c<1)
        yield np.stack([a,c,node,M,speed,gm,err],axis=1)[ok],center
def project(p,dt):
    a,c,node,M,speed,gm,err=p.T
    phi=M[:,None]+speed[:,None]*dt
    x=a[:,None]*np.cos(phi);y=a[:,None]*np.sin(phi)
    sn=np.sin(node[:,None]);cs=np.cos(node[:,None])
    return np.stack([cs*x-sn*y*c[:,None],sn*x+cs*y*c[:,None],y*np.sqrt(1-c[:,None]**2)],axis=-1)
def run(n):
    s,cd,t=assemble()
    axes=basis(204.95251,19.23616)
    mats=np.stack([np.linalg.inv(mat)@basis(ra,dec)[:2]@axes.T*206264.806/(d*149597870.7) for mat,(ra,dec,d) in zip(cd,eph)])
    # Mask known inner-source peaks and the primary core.
    inner=np.array([[-1,9],[-4,-11],[-5,18],[2,-7],[2,6],[2,-9]])
    blocks=[]
    for b,center in family(n):blocks.append(b)
    allp=np.concatenate(blocks)
    print('compatible',len(allp),flush=True)
    best=np.full(720,-np.inf);count=np.zeros(720,int)
    for start in range(0,len(allp),65536):
        p=allp[start:start+65536]
        vec=project(p,t-center-(eph[:,2]-50.8514)*499.00478/86400)
        tab=np.empty((6,6,len(p)),dtype='float32')
        for i,mat in enumerate(mats):
            uv=vec@mat.T
            valid=(np.linalg.norm(uv,axis=2)>5)&(np.linalg.norm(uv-inner[i],axis=2)>3.5)
            z=ndi.map_coordinates(s[i],[K+uv[:,:,1],K+uv[:,:,0]],order=1)
            tab[i]=np.where(valid,np.clip(z,-4,4),-100).T
        for j,order in enumerate(permutations(range(6))):
            scores=tab[np.arange(6),order]
            val=(scores.sum(axis=0)-scores.max(axis=0))/np.sqrt(5.)
            count[j]+=(val>-20).sum()
            if val.max()>best[j]:
                best[j]=val.max()
                if j==0:
                    h=val.argmax()
                    print('lead',best[0],p[h],np.einsum('ijk,ik->ij',mats,vec[h]),scores[:,h],flush=True)
    print('result',count[0],count.min(),count.max(),best[0],(best>=best[0]).sum(),np.quantile(best,[.5,.95,.99,1]))
if __name__=='__main__':run(int(sys.argv[1]))
