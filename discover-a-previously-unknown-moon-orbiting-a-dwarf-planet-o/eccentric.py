"""Chunked Sobol search of exterior bound elliptical orbits."""
from wide import *
def ellipse(u,t):
    a=18000+30000*u[:,0]
    c=2*u[:,1]-1
    node=2*np.pi*u[:,2,None]
    M=2*np.pi*u[:,3,None]+(t-t[0])*86400*np.sqrt(80.5/a[:,None]**3)
    e=(.45*u[:,4])[:,None];arg=2*np.pi*u[:,5,None]
    E=M.copy()
    for _ in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(np.abs(E-e*np.sin(E)-M))<1e-9
    r=a[:,None]*206264.806/(41.64*149597870.7)
    X=r*(np.cos(E)-e);Y=r*np.sqrt(1-e*e)*np.sin(E)
    x=X*np.cos(arg)-Y*np.sin(arg)
    y=c[:,None]*(X*np.sin(arg)+Y*np.cos(arg))
    sn=np.sin(node);cs=np.cos(node)
    sky=np.stack([cs*x-sn*y,sn*x+cs*y],axis=-1)
    d=np.linalg.norm(sky,axis=2)
    m=(a*(1-e[:,0])>16000)&(d.min(axis=1)>.54)&(d.max(axis=1)<1.68)
    return u[m],sky[m]
def scan(n,s,t,cd):
    sampler=qmc.Sobol(d=6,seed=202517827)
    best=np.full(720,-np.inf)
    total=0
    for block in range(2**(n-17)):
        u,sky=ellipse(sampler.random(2**17),t)
        total+=len(u)
        tab=np.empty((6,6,len(u)),dtype='float32')
        for i,mat in enumerate(cd):
            uv=sky@np.linalg.inv(mat).T
            tab[i]=np.clip(ndi.map_coordinates(s[i],[K+uv[:,:,1],K+uv[:,:,0]],order=1),-4,5).T
        for j,order in enumerate(permutations(range(6))):
            acc=np.zeros(len(u),dtype='float32')
            mx=np.full_like(acc,-np.inf)
            for i,o in enumerate(order):
                acc+=tab[i,o]
                np.maximum(mx,tab[i,o],out=mx)
            z=acc-mx
            if z.max()>best[j]:
                best[j]=z.max()
                if j==0:
                    k=z.argmax()
                    print('lead',block,best[0]/np.sqrt(5),u[k],sky[k],tab[np.arange(6),np.arange(6),k],flush=True)
        if (block+1)%16==0:print('progress',block+1,total,np.sum(best>=best[0]),flush=True)
    print('final',total,best[0]/np.sqrt(5),np.sum(best>=best[0]),np.quantile(best/np.sqrt(5),[.5,.95,.99,1]),flush=True)
if __name__=='__main__':
    f,cd,t=readq()
    scan(int(sys.argv[1]),reduce(f),t,cd)
