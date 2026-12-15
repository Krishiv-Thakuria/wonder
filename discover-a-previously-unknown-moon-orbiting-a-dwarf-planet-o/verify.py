"""Fixed-track split diagnostics for the exploratory Haumea search."""
from drift import *
def get(data):
    f=data['f']
    groups=np.split(np.arange(len(f)),np.flatnonzero(np.diff(data['t'])>.012)+1)
    for label,offset in [('odd',1),('even',0),('full',None)]:
        sel=[i[offset::2] if offset!=None else i for i in groups]
        yield label,np.array([np.median(f[i],axis=0) for i in sel])
    yield 'trim',np.array([np.sort(f[i],axis=0)[4:-4].mean(axis=0) for i in groups])
def evaluate(v,xy):
    z=residual(v)
    vals=np.stack([ndi.map_coordinates(a,[K+p[:,1],K+p[:,0]],order=1) for a,p in zip(z,xy.transpose(1,0,2))],axis=1)
    vals=np.clip(vals,-4,4)
    return (vals.sum(axis=1)-vals.max(axis=1))/3,vals
if __name__=='__main__':
    d=np.load('deep.npz')
    u,bank=tracks(21,d['t'],d['cd'])
    xy=bank[795398]
    print('target',u[795398])
    del bank
    theta=np.arange(360)*np.pi/180
    c=np.cos(theta)[:,None];s=np.sin(theta)[:,None]
    r=np.stack([xy[:,0]*c-xy[:,1]*s,xy[:,1]*c+xy[:,0]*s],axis=-1)
    for label,v in get(np.load('frames2010.npz')):
        stat,z=evaluate(v,r)
        print(label,'score',stat[0],'angles >=',sum(stat>=stat[0]),'values',np.round(z[0],2))
        print('reverse',evaluate(v,r[:1,::-1])[0])
    # Change the order of the whole series while retaining most temporal correlations.
    y=residual(d['v'])
    z=np.array([np.roll(np.arange(10)[::a],b) for a in (1,-1) for b in range(10)])
    _,bank=tracks(21,d['t'],d['cd'])
    for row in z:
        val,_=evaluate(d['v'][row],bank)
        print('ordered',row,val.max(),flush=True)
