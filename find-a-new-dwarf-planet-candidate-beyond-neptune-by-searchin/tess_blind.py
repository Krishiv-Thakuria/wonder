"""Scan curved moving paths in a TESS sector before consulting an ephemeris."""
from tess_stack import *
from sky import basis,SYSTEM
import ctypes as ct,subprocess
from scipy.ndimage import maximum_filter


def tracks(t,w,shape,step=1.,location=None):
    # Project displacement across the sector onto the plane at the field center.
    # Solve for the range minimizing the required transverse heliocentric speed.
    ny,nx=shape
    center=np.array([(nx-1)*.5,(ny-1)*.5])
    u=vec(*w.all_pix2world([center],0)[0])
    b=basis(u)
    j=vec(*w.all_pix2world(center+np.eye(2),0).T)@b[:2].T
    dt=t-(t[0]+t[-1])/2
    middle=np.array([t[0]-dt[0]])
    rel=earth(t)-earth(middle)
    if location is not None:rel+=location(t)-location(middle)
    obs=rel@b.T
    base=obs[-1]-obs[0]
    span=dt[-1]-dt[0]
    dy,dx=np.mgrid[-ny:ny+step:step,-nx:nx+step:step]
    xy=np.c_[dx.ravel(),dy.ravel()]
    motion=xy@j
    distance=-(motion@base[:2])/np.maximum(1.e-15,np.sum(motion**2,axis=1))
    distance=distance.clip(30.,360.)
    velocity=(motion*distance[:,None]+base[:2])/span
    # Include a half-grid margin for discretization and radial motion.
    usable=(norm(velocity)<np.sqrt(2*SYSTEM/distance)+.85*distance*np.linalg.norm(j,axis=1).max()/span)
    r=distance[usable]
    v=velocity[usable]
    position=(dt[None,:,None]*v[:,None,:]-obs[None,:,:2])/(r[:,None,None]-obs[None,:,2:])
    return xy[usable],r,position@np.linalg.inv(j)


def library():
    dst=base/'tess-scan.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','tess_scan.cpp','-o',dst],check=True)
    f=ct.CDLL(str(dst.resolve())).sweep
    f.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p]
    f.restype=ct.c_int
    return f


def search(t,h,v,w,step,location=None):
    h=np.ascontiguousarray(h,dtype='f4')
    v=np.ascontiguousarray(v,dtype='f4')
    f=library()
    nt,ny,nx=h.shape
    xy,r,track=tracks(t,w,(ny,nx),step,location)
    print('paths',len(r),'per direction','positions',nx*ny,flush=True)
    result=[]
    for direction in [1,-1]:
        total=0
        paths=0
        peaks=[]
        for start in range(0,len(r),50):
            if paused():raise RuntimeError('paused')
            o=np.ascontiguousarray(track[start:start+50]*direction,dtype='f8')
            maps=np.empty((len(o),ny,nx),dtype='f4')
            if f(h.ctypes.data,v.ctypes.data,nt,ny,nx,o.ctypes.data,len(o),maps.ctypes.data):
                raise RuntimeError("invalid sweep dimensions")
            for k,z in enumerate(maps):
                vals=z[z!=0]
                if len(vals)<100:continue
                paths+=1
                total+=len(vals)
                center=np.median(vals)
                scatter=1.4826*np.median(abs(vals-center))
                if scatter<=0:continue
                m=np.where(z!=0,(z-center)/scatter,-np.inf)
                a,b=np.where((m==maximum_filter(m,size=5))&(m>3.6))
                for y,x in zip(a,b):peaks.append((float(m[y,x]),int(x),int(y),start+k))
        ranked=[]
        for p,x,y,k in sorted(peaks,reverse=True):
            if any((x-x0)**2+(y-y0)**2<6 and norm(xy[k]-xy[k0])<6 for _,x0,y0,k0 in ranked):continue
            ranked.append((p,x,y,k))
            if len(ranked)==30:break
        print('direction',direction,'distinct velocities',paths,'evaluations',total,'peaks',len(peaks),flush=True)
        for j,(p,x,y,k) in enumerate(ranked):
            path=direction*track[k]+[x,y]
            f0,v0=estimate(h,v,path[:,None,:])
            good=(path[:,0]>=2)&(path[:,0]<nx-3)&(path[:,1]>=2)&(path[:,1]<ny-3)
            # Five disjoint sections let a single artifact veto a nominal peak.
            values=[float(score(f0[ids]*good[ids,None],v0[ids]*good[ids,None])[0]) for ids in np.array_split(np.arange(nt),5)]
            result.append(dict(direction=direction,rank=j,x=x,y=y,index=k,dx=direction*xy[k,0],dy=direction*xy[k,1],
                score=p,r=r[k],tested=total,paths=paths,peaks=len(peaks),**{f'b{i}':a for i,a in enumerate(values)}))
    return pd.DataFrame(result),track


def run(name,step):
    t,h,v,n,w,sha=product(name)
    from tess_site import trajectory
    location=trajectory(name)
    results,paths=search(t,h,v,w,step,location)
    p=base/(name.replace(' ','')+'-scan.csv')
    if not len(results):return
    results.to_csv(p,index=False)
    # Compare after fixing the ranking.
    predicted=w.all_world2pix(np.column_stack(lonlat(geocentric(name,t)-location(t))),0)
    results['offset']=[np.sqrt(np.mean(norm(paths[r.index]*r.direction+[r.x,r.y]-predicted)**2)) for r in results.itertuples()]
    results['sha']=sha
    results.to_csv(p,index=False)
    print(results.groupby('direction').head(4).drop(columns=['sha']).round(3).to_string(index=False),flush=True)
    print('nearest',results.nsmallest(1,'offset').drop(columns=['sha']).round(3).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=list(cases))
    p.add_argument('--step',type=float,default=1.)
    args=p.parse_args()
    run(args.name,args.step)
