"""Generate Kepler-view tracks and inject artificial moving point sources on C9 frames."""
from k2_residual import *
from sky import EQ2ECL
from scipy.special import erf
from scipy.ndimage import shift
from season_fifth import predict

class Field:
    def __init__(self,n=96,rect=np.s_[20:1044,12:1112],paths=None,curve=None):
        self.rect=rect
        self.t,self.w,self.h,self.a=series(files(n) if paths is None else paths,rect)
        self.id=len(self.t)//2
        self.ref=self.w[self.id]
        sy,sx=rect
        self.x=x=sx.start
        self.y=y=sy.start
        self.center=np.array([(sx.start+sx.stop-1)/2,(sy.start+sy.stop-1)/2])
        self.axis=basis(vec(*self.ref.all_pix2world([self.center],0)[0]))
        self.epoch=self.t[self.id]
        self.dt=self.t-self.epoch
        if curve is None:curve=trajectory()
        self.obs=curve(self.t)
        self.vel=curve(self.epoch,1)
        self.delta=self.obs-self.obs[self.id]
    def tracks(self,src,rho,speed,slope):
        # Distances are measured from the spacecraft. The Cartesian state is
        # initialized at light emission, so positions refer to the middle image.
        a,d=self.ref.all_pix2world(src+[self.x,self.y],0).T
        line=vec(a,d)
        pos=line*rho[:,None]+self.obs[self.id]
        pro=unit(np.cross(EQ2ECL[2],pos))
        up=unit(np.cross(pos,pro))
        velocity=(speed[:,None]*pro+slope[:,None]*up)*np.sqrt(SYSTEM/norm(pos))[:,None]
        if (norm(velocity)**2*norm(pos)>=2.*SYSTEM).any():raise ValueError('unbound')
        s=np.c_[pos,velocity]
        dt=self.dt+rho[:,None]/C
        u=predict(s,dt,self.obs)[0]
        out=[]
        for i,w in enumerate(self.w):
            rd=np.stack(lonlat(u[:,i]),axis=1)
            out.append(w.all_world2pix(rd,0,quiet=True)-[self.x,self.y])
        return np.stack(out),s
    def plants(self,nx=12,ny=10,seed=13):
        rng=np.random.default_rng(seed)
        _,h,w=self.a.shape
        step=np.array([w/nx,h/ny])
        center=np.mgrid[0:nx,0:ny].reshape(2,-1).T
        center=(center+.5+rng.uniform(-.15,.15,size=center.shape))*step
        n=len(center)
        rho=rng.uniform(31.,88.,n)
        speed=rng.uniform(.72,1.19,n)
        slope=rng.uniform(-.43,.43,n)
        flux=np.resize(np.array([0.,4.,8.,16.,32.,64.]),n)
        rng.shuffle(flux)
        xy,s=self.tracks(center,rho,speed,slope)
        good=(xy[:,:,0]>5)&(xy[:,:,0]<w-6)&(xy[:,:,1]>5)&(xy[:,:,1]<h-6)
        keep=good.all(axis=0)
        return xy[:,keep],flux[keep],rho[keep],s[keep]
    def inject(self,xy,flux,width=.69):
        b=self.a.copy()
        _,h,w=b.shape
        def psf(t):
            return .5*(erf((t+.5)/(width*np.sqrt(2.)))-erf((t-.5)/(width*np.sqrt(2.))))
        for im,positions in zip(b,xy):
            x,y=positions.T
            dx,dy=np.mgrid[-4:5,-4:5].reshape(2,-1)
            i=x.round().astype(int)[:,None]+dx
            j=y.round().astype(int)[:,None]+dy
            q=psf(i-x[:,None])*psf(j-y[:,None])
            assert (i>=0).all() and (i<w).all() and (j>=0).all() and (j<h).all()
            np.add.at(im,(j,i),flux[:,None]*q)
        return b

def process(cube,npc=None,block=128):
    n,h,w=cube.shape
    amp=np.zeros(cube.shape,'f4')
    wt=np.zeros_like(amp)
    stats=[]
    for x in range(0,w,block):
        if stop():raise SystemExit
        for y in range(0,h,block):
            rows=slice(max(0,y-6),min(h,y+block+6))
            cols=slice(max(0,x-6),min(w,x+block+6))
            a=cube[:,rows,cols]
            z,u,info=remove(a,npc)
            p,q=matched(z,u)
            inside=np.s_[:,y-rows.start:y-rows.start+block,x-cols.start:x-cols.start+block]
            dst=np.s_[:,y:y+block,x:x+block]
            amp[dst]=p[inside]
            wt[dst]=q[inside]
            stats.append(dict(x=x,y=y,**info))
    return amp,wt,pd.DataFrame(stats)

def sample(res,weight,xy):
    nums=[];wts=[]
    for i,pts in enumerate(xy):
        coords=pts.T[::-1]
        z=map_coordinates(res[i],coords,order=1)
        w=map_coordinates(weight[i],coords,order=1)
        nums.append(z);wts.append(w)
    z=np.stack(nums)
    w=np.stack(wts)
    valid=w>.01
    w=np.minimum(w,.32)*valid
    return (np.sum(np.clip(z,-5.,5.)*w,axis=0)/np.maximum(1.e-5,norm(w.T))),valid.sum(axis=0),z,w

def test(n=96,npc=None):
    f=Field(n,np.s_[220:604,320:704])
    print('visits',len(f.t),'span',round(np.ptp(f.t),4),flush=True)
    xy,flux,rho,s=f.plants(15,16)
    b=f.inject(xy,flux)
    info=pd.DataFrame(dict(rho=rho,flux=flux))
    for key,cube in [('orig',f.a),('plus',b)]:
        p,q,stats=process(cube,npc)
        print(key,stats.median().round(3).to_dict(),flush=True)
        score,count,z,w=sample(p,q,xy)
        info[key]=score;info[key+'n']=count
    info['response']=info.plus-info.orig
    print('controls',info.orig.mean(),info.orig.std(),np.percentile(info.orig,[1,50,99]))
    print(info.groupby('flux').agg(n=('flux','size'),frames=('plusn','median'),med=('plus','median'),
            signal=('response','median'),above=('plus',lambda x:sum(x>=5.5))).round(3).to_string(),flush=True)
    return info
if __name__=='__main__':test(*map(int,sys.argv[1:]))
