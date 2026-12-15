"""Refit centers in injected CFHT pairs and at the mass-grid limiting paths."""
from cfht_pair import *
from september import *
def render(p,uv):
    return ndi.map_coordinates(p,[Y[use]+13-uv[:,1,None],X[use]+13-uv[:,0,None]],order=3,prefilter=False)
def model(p,uv,d,q):
    z=render(p,uv)
    if q:z+=q*render(p,uv+d)
    return z
def loss(z,p,c,d,q,err):
    # Fit centers, amplitudes and background for all noise trials simultaneously.
    uv=np.tile(c,(len(z),1))
    h=np.ones((len(z),1));b=np.zeros_like(h)
    for it in range(6):
        m=model(p,uv,d,q)
        dx=(model(p,uv+[.01,0],d,q)-model(p,uv-[.01,0],d,q))/.02
        dy=(model(p,uv+[0,.01],d,q)-model(p,uv-[0,.01],d,q))/.02
        A=np.stack([h*dx,h*dy,m,np.ones_like(m)],axis=1)/err
        r=(z-h*m-b)/err
        g=np.linalg.solve(A@A.transpose(0,2,1),A@r[:,:,None])[:,:,0]
        uv+=np.clip(g[:,:2],-.4,.4)
        h+=g[:,2:3];b+=g[:,3:]
    return np.sum(((z-h*model(p,uv,d,q)-b)/err)**2,axis=1)
def check(path,n):
    data=prepare()
    assert len(data)==4
    if path=='rings':
        g=np.array(list(product([.15,.20,.25,.30,.35,.40],range(0,360,10))))
        angle=np.deg2rad(g[:,1])
        pos=g[:,0,None]*np.c_[np.sin(angle),np.cos(angle)]
    else:
        g=np.loadtxt(path,usecols=[1,2,*range(11,18)])
        pos=np.array([simulate(q[3:7],q[2]*.66743,delta,mat,dist,offset=q[7:]*100) for q in g])/1000
    rng=np.random.default_rng(202209180)
    offsets=rng.uniform(-21,21,(3500,2))
    backgrounds=[]
    for name,a,sigma,f,idx,v,M,t in frames():
        if not name.startswith('27837'):continue
        xy=np.rint(offsets@M+f[:2]).astype(int)
        backgrounds.append(a[Y[use]+xy[:,1,None],X[use]+xy[:,0,None]]/f[2])
    bg=np.array(backgrounds)
    scales=np.array([d[-1] for d in data])
    bg=bg[:,(abs(bg)/scales[:,None,None]).max(axis=(0,2))<7][:,:n]
    assert bg.shape[1]==n
    for k in sorted(set.intersection(*(set(d[3]) for d in data))):
        psf=[ndi.spline_filter(p,order=3) for p in [np.median([l for j,l in lib.items() if j!=k],axis=0) for z,c,M,lib,sig in data]]
        for j,xy in enumerate(pos):
            for q in [.06,.09]:
                stat=0
                for (z,c,M,lib,sig),sky,p in zip(data,bg,psf):
                    d=xy@M
                    phase=c+rng.uniform(-.4,.4,(n,2))
                    pair=model(ndi.spline_filter(lib[k],order=3),phase,d,q)/(1+q)
                    # Sky noise plus approximate normalized shot noise for both components.
                    sim=pair+sky+rng.normal(size=pair.shape)*np.sqrt(.00035*np.maximum(pair,0))
                    trial=np.vstack((z[use],sim))
                    err=np.sqrt(sig**2+.00035*np.maximum(z[use],0))
                    stat+=loss(trial,p,c,d,0,err)-loss(trial,p,c,d,q,err)
                print('case',k,g[j,0],g[j,1],q,round(norm(xy),4),round(stat[0],2),round(np.median(stat[1:]),2),sum(stat[1:]<=stat[0]),n,flush=True)
if __name__=='__main__':check(sys.argv[1],int(sys.argv[2]))
