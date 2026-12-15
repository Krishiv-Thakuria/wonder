"""Long baseline search for wide Haumea companions with changing geometry."""
import snapshot
import numpy as np
from search import *
from quaoar import basis
from scipy.stats import qmc
from itertools import permutations
import sys
K=93
# JPL Horizons geocentric astrometric directions and distances, in visit order.
eph=np.array([[210.68163,16.89490,51.29870],[210.01678,18.06191,49.94105],
              [209.47328,17.91575,50.50209],[221.04020,14.23264,49.17368],
              [220.72290,14.48319,48.96245],[220.53720,14.57549,48.92042]])
def assemble():
    # Use larger stamps for the wide-field survey.
    snapshot.k=K
    snapshot.y,snapshot.x=np.mgrid[-K:K+1,-K:K+1]
    snapshot.dist=np.hypot(snapshot.y,snapshot.x)
    stacks=[];cds=[];times=[]
    for key,rs in group(['HAUMEA']).items():
        if rs[0]['proposal_id'] not in ('13873','18002'):continue
        f,pars,cd=snapshot.register(rs)
        assert len(rs) in (22,28) and np.std(pars[:,:2],axis=0).max()<.5
        scale=f[:,snapshot.dist<4].sum(axis=1)
        a=np.median(f/scale[:,None,None],axis=0)
        stacks.append(a);cds.append(cd)
        times.append(np.mean([r['t_min']+r['t_exptime']/172800 for r in rs]))
    assert len(stacks)==6
    z=[]
    for i,a in enumerate(stacks):
        ref=np.median(np.delete(stacks,i,axis=0),axis=0)
        im=score(a-ref)
        print(i,times[i],[(round(float(v),2),int(x),int(y)) for v,x,y in peaks(im,40,88)[:3]],flush=True)
        z.append(im)
    return np.array(z),np.array(cds),np.array(times)
def xyz(u,t):
    a=78000+56000*u[:,0,None]
    c=2*u[:,1,None]-1
    node=2*np.pi*u[:,2,None]
    gm=267.1*(.99+.02*u[:,6,None])
    M=2*np.pi*u[:,3,None]+(t-t[0])*86400*np.sqrt(gm/a**3)
    e=.2*u[:,4,None];arg=2*np.pi*u[:,5,None]
    E=M.copy()
    for _ in range(5):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    X=a*(np.cos(E)-e);Y=a*np.sqrt(1-e*e)*np.sin(E)
    x=X*np.cos(arg)-Y*np.sin(arg)
    y=X*np.sin(arg)+Y*np.cos(arg)
    sn=np.sin(node);cs=np.cos(node)
    return np.stack([cs*x-sn*y*c,sn*x+cs*y*c,y*np.sqrt(1-c*c)],axis=-1)
def run(n,s,cd,t):
    sampler=qmc.Sobol(d=7,seed=136108)
    best=np.full(720,-np.inf)
    nums=np.zeros(720,dtype=int)
    # Work in a fixed tangent basis. At each visit reproject the three-vector.
    axes=basis(215,16)
    sky=np.stack([basis(ra,dec)[:2]@axes.T*206264.806/(d*149597870.7) for ra,dec,d in eph])
    t=t-eph[:,2]*499.00478/86400
    for block in range(2**(n-16)):
        u=sampler.random(2**16)
        u=u[(78000+56000*u[:,0])*(1-.2*u[:,4])>75000]
        vec=xyz(u,t)
        # Require separation in the search annulus under every time reassignment.
        # Conservative common region avoids changing the bank for different orders.
        ok=np.ones(len(vec),bool)
        for mat in sky:
            d2=np.sum((vec@mat.T)**2,axis=2)
            ok&=((d2>1.62**2)&(d2<3.33**2)).all(axis=1)
        vec=vec[ok];u=u[ok]
        if not len(u):continue
        tab=np.empty((6,6,len(u)),dtype='float32')
        for i,mat in enumerate(cd):
            uv=vec@(np.linalg.inv(mat)@sky[i]).T
            tab[i]=np.clip(ndi.map_coordinates(s[i],[K+uv[:,:,1],K+uv[:,:,0]],order=1),-4,5).T
        for j,order in enumerate(permutations(range(6))):
            acc=np.zeros(len(u),dtype='float32')
            mx=np.full_like(acc,-np.inf)
            for i,o in enumerate(order):
                acc+=tab[i,o]
                np.maximum(mx,tab[i,o],out=mx)
            z=acc-mx
            nums[j]+=len(u)
            if z.max()>best[j]:
                best[j]=z.max()
                if j==0:
                    h=z.argmax()
                    print('lead',block,best[0]/np.sqrt(5),u[h],np.einsum('ijk,ik->ij',sky,vec[h]),tab[np.arange(6),np.arange(6),h],flush=True)
        if (block+1)%32==0:print('progress',block+1,nums[0],np.sum(best>=best[0]),flush=True)
    print('final',nums[0],best[0]/np.sqrt(5),np.sum(best>=best[0]),np.quantile(best/np.sqrt(5),[.5,.95,.99,1]),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),*assemble())
