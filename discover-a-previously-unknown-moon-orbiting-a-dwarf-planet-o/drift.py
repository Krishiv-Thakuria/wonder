"""Search ten HST orbital bins for a close, moving Haumea satellite."""
from deep import *
from mkouter import orders
def tracks(n,t,cd):
    u=qmc.Sobol(d=4,seed=12243).random_base2(n)
    a=9500+11500*u[:,0,None]
    c=2*u[:,1,None]-1
    node=2*np.pi*u[:,2,None]
    phi=2*np.pi*u[:,3,None]+(t-np.mean(t))*86400*np.sqrt(267.1/a**3)
    r=a*206264.806/(50.8514*149597870.7)
    x=r*np.cos(phi);y=r*c*np.sin(phi)
    sn=np.sin(node);cs=np.cos(node)
    sky=np.stack([cs*x-sn*y,sn*x+cs*y],axis=-1)
    xy=sky@np.linalg.inv(cd.mean(axis=0)).T
    d=np.linalg.norm(xy,axis=2)
    good=(d.min(axis=1)>7.5)&(d.max(axis=1)<15)&(np.linalg.norm(xy[:,-1]-xy[:,0],axis=1)>2)
    return u[good],xy[good]
def permutation(z,xy,count):
    vals=[]
    tab=np.empty((10,10,len(xy)),dtype='float32')
    for i,im in enumerate(z):
        tab[i]=np.clip(ndi.map_coordinates(im,[K+xy[:,:,1],K+xy[:,:,0]],order=1),-4,4).T
    for j,order in enumerate(orders(10,count,12243)):
        total=np.zeros(len(xy),dtype='float32')
        mx=np.full_like(total,-np.inf)
        for i,o in enumerate(order):
            total+=tab[i,o]
            np.maximum(mx,tab[i,o],out=mx)
        val=(total-mx)/3
        if j==0:
            h=val.argmax()
            print('best',h,xy[h],tab[np.arange(10),np.arange(10),h],flush=True)
        vals.append(val.max())
        if j%500==499:print('orders',j+1,flush=True)
    print('tail',vals[0],np.sum(np.array(vals)>=vals[0]),count,np.quantile(vals,[.5,.95,.99,1]),flush=True)
if __name__=='__main__':
    data=np.load('deep.npz')
    u,xy=tracks(int(sys.argv[1]),data['t'],data['cd'])
    print('retained',len(u),'max matrix change',np.max(abs(data['cd']-data['cd'].mean(axis=0))),flush=True)
    permutation(residual(data['v']),xy,int(sys.argv[2]))
