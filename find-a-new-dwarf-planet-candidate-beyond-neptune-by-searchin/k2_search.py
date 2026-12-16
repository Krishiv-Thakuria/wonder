"""Blind search on Kepler-view tracks with reversed-motion and planted controls."""
from k2_tracks import *
from scipy.spatial import cKDTree
import ctypes as ct,subprocess

def bank(f,gap=1.5):
    # Cover angular displacements by sampling apparent velocities
    # at Kepler. A representative orbit supplies the along-track curvature.
    r=np.geomspace(27.,250.,95)
    v=np.arange(-1.34,1.36,.074)
    x,y=np.meshgrid(v,v)
    good=x*x+y*y<1.89
    x=x[good];y=y[good]
    h=unit(np.cross(EQ2ECL[2],f.axis[2]))
    z=np.cross(f.axis[2],h)
    speed=np.sqrt(SYSTEM/(r[:,None]+.8))[:,:,None]*(x[None,:,None]*h+y[None,:,None]*z)
    tangent=(speed-f.vel)@f.axis[:2].T/r[:,None,None]
    disp=AS*np.ptp(f.t)*tangent.reshape(-1,2)/3.98
    allowed=norm(disp)>2.7
    index=np.flatnonzero(allowed)
    key=np.round(disp[index]/gap)
    # Choose the member nearest each grid center.
    order=np.argsort(norm(disp[index]-key*gap))
    _,k=np.unique(key[order],axis=0,return_index=True)
    j=index[order[k]]
    row,col=np.unravel_index(j,tangent.shape[:2])
    return np.c_[r[row],x[col],y[col]]

def compile_grid():
    src=Path('k2_velocities.cpp')
    lib=base/('grid-'+hashlib.sha256(src.read_bytes()).hexdigest()[:12]+'.so')
    if not lib.is_file():
        subprocess.run(['c++','-O3','-ffast-math','-fPIC','-shared','-std=c++17',str(src),'-o',str(lib)],check=True)
    proc=ct.CDLL(str(lib.resolve())).search_grid
    ptr=ct.c_void_p
    proc.argtypes=[ptr,ptr]+[ct.c_int]*4+[ptr]+[ct.c_int]*4+[ct.c_float,ptr,ptr]
    proc.restype=ct.c_int
    return proc

def search(f,p,q,grid,reverse=False,block=310,minimum=.58):
    base.mkdir(exist_ok=True,parents=True)
    proc=compile_grid()
    nt,ny,nx=f.a.shape
    assert q.shape==p.shape==f.a.shape and len(grid)>0
    wt=np.clip(q,0.,.32)
    wt[wt<.01]=0.
    raw=np.ascontiguousarray(np.clip(p,-4.5,4.5)*wt,'f4')
    w=np.ascontiguousarray(wt**2,'f4')
    best=np.zeros((ny,nx),'f4');which=np.full(best.shape,-1,'i4')
    # Calculate tracks in detector coordinates at the center of each tile.
    # Reversal keeps pointing offsets intact.
    for x in range(0,nx,block):
        for y in range(0,ny,block):
            if stop():raise SystemExit
            x1=min(nx,x+block);y1=min(ny,y+block)
            centers=np.tile([(x1+x-1)*.5,(y1+y-1)*.5],(len(grid),1))
            xy,_=f.tracks(centers,*grid.T)
            if reverse:
                points=centers[:1]+[f.x,f.y]
                uv=f.ref.all_pix2world(points,0)
                fixed=np.stack([g.all_world2pix(uv,0,quiet=True) for g in f.w])-[f.x,f.y]
                xy=2.*fixed-xy
            delta=np.ascontiguousarray(np.rint((xy-centers).transpose(1,0,2)),dtype=np.int32)
            assert np.abs(delta).max()<800
            rc=proc(raw.ctypes.data,w.ctypes.data,nt,ny,nx,len(grid),delta.ctypes.data,x,x1,y,y1,
                    minimum*nt,best.ctypes.data,which.ctypes.data)
            if rc:raise ValueError(rc)
    return np.sqrt(best),which

def peaks(best,which,grid,limit=4.):
    i,j=np.where((maximum_filter(best,size=7)==best)&(best>limit))
    order=np.argsort(-best[i,j])
    i=i[order];j=j[order]
    a=pd.DataFrame(dict(x=j,y=i,score=best[i,j],key=which[i,j]))
    a[['rho','prograde','normal']]=grid[a.key.to_numpy()]
    return a

def preliminary(n=11,npc=5):
    f=Field(n,np.s_[220:604,320:704])
    grid=bank(f)
    print('visits',len(f.t),np.ptp(f.t),'days',len(grid),'orbits',flush=True)
    xy,flux,rho,s=f.plants(15,16)
    ref=xy[f.id]
    for key,cube in [('raw',f.a),('planted',f.inject(xy,flux))]:
        p,q,stats=process(cube,npc)
        for reverse in ([False,True] if key=='raw' else [False]):
            sec=time.monotonic()
            b,w=search(f,p,q,grid,reverse=reverse)
            a=peaks(b,w,grid,3.8)
            print(key,reverse,'time',round(time.monotonic()-sec,2),'peaks',len(a),
                  'best',a.score.head(5).round(3).tolist(),flush=True)
            if key=='planted':
                for threshold in [5.,5.5,6.,7.]:
                    m=a[a.score>threshold]
                    d=cKDTree(m[['x','y']]).query(ref)[0]
                    print('cut',threshold,'total',len(m),'by flux',
                         {int(v):int(sum(d[flux==v]<1.65)) for v in np.unique(flux)},flush=True)
if __name__=='__main__':preliminary(*map(int,sys.argv[1:]))
