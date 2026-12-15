"""Orientation-free circular orbit bank outside Weywot, tested under permutations."""
from quaoar import *
from scipy.stats import qmc
def draw(n,t,lo=18000.,hi=48000.):
    # Sobol dimensions are radius, cos(inclination), ascending node and phase.
    u=qmc.Sobol(d=4,scramble=True,seed=17827).random_base2(n)
    a=lo+u[:,0]*(hi-lo)
    c=2*u[:,1]-1
    node=2*np.pi*u[:,2]
    phi=u[:,3,None]*2*np.pi+(t-t[0])*86400*np.sqrt(80.5/a[:,None]**3)
    r=a[:,None]*206264.806/(41.64*149597870.7)
    x=r*np.cos(phi); y=r*c[:,None]*np.sin(phi)
    sn=np.sin(node[:,None]);cs=np.cos(node[:,None])
    return u,np.stack([cs*x-sn*y,sn*x+cs*y],axis=-1).astype('float32')
def bank(n,s,t,cd):
    u,sky=draw(n,t)
    # Require the entire apparent orbit segment to clear the bright inner region.
    good=(np.linalg.norm(sky,axis=2)>.54).all(axis=1)
    u,sky=u[good],sky[good]
    print('survive',len(u),flush=True)
    # Precompute visit scores at every possible time assignment.
    tables=np.empty((6,6,len(u)),dtype='float32')
    for i,mat in enumerate(cd):
        for j in range(6):
            xy=sky[:,j]@np.linalg.inv(mat).T
            tables[i,j]=np.clip(ndi.map_coordinates(s[i],[K+xy[:,1],K+xy[:,0]],order=1),-4,5)
    return u,sky,tables
def outer(n,s,t,cd):
    u,sky,tab=bank(n,s,t,cd)
    values=[]
    for j,order in enumerate(permutations(range(6))):
        acc=np.zeros(len(u),dtype='float32')
        mx=np.full_like(acc,-np.inf)
        for i,o in enumerate(order):
            acc+=tab[i,o]
            np.maximum(mx,tab[i,o],out=mx)
        z=(acc-mx)/np.sqrt(5.)
        if j==0:
            k=z.argmax()
            print('best',z[k],u[k],sky[k],tab[np.arange(6),np.arange(6),k],flush=True)
        values.append(z.max())
    print('permutations',np.sum(np.array(values)>=values[0]),len(values),np.quantile(values,[.5,.95,.99,1]),flush=True)
if __name__=='__main__':
    f,cd,t=readq()
    outer(int(sys.argv[1]),reduce(f),t,cd)
