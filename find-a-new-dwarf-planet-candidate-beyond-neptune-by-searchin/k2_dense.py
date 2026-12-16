"""Low-memory two-direction search of the 95-visit channel with earlier dates held out."""
from k2_reserved import *
from k2_search import ct,subprocess,peaks,bank
from concurrent.futures import ThreadPoolExecutor
import gc
deep=base/'dense95'
def visits():
    ix=np.sort(keys())
    return [root/f'{j}.npz' for j in ix if j!=1722]

def compiled():
    src=Path('k2_dense.cpp')
    lib=base/('dense-'+hashlib.sha256(src.read_bytes()).hexdigest()[:12]+'.so')
    if not lib.is_file():
        subprocess.run(['c++','-O3','-ffast-math','-fPIC','-shared','-std=c++17',str(src),'-o',str(lib)],check=True)
    proc=ct.CDLL(str(lib.resolve())).stack_dense
    ptr=ct.c_void_p
    proc.argtypes=[ptr]+[ct.c_int]*4+[ptr]+[ct.c_int]*5+[ptr,ptr]
    proc.restype=ct.c_int
    return proc

def foreground(f):
    b,u=forecast(f.t)
    near=np.concatenate([u[b.region=='near'],extra(f.t)[:1]])
    return np.stack([w.all_world2pix(np.stack(lonlat(row),axis=1),0,quiet=True)-[f.x,f.y]
                      for w,row in zip(f.w,near.transpose(1,0,2))])

def tiles(f,rank=16,side=128):
    n,h,w=f.a.shape
    assert n<=99
    near=foreground(f)
    for y in range(0,h,side):
        for x in range(0,w,side):
            if stop():raise SystemExit
            r,c=max(y-6,0),max(x-6,0)
            part=f.a[:,r:y+side+6,c:x+side+6]
            a,b,stats=remove(part,rank)
            p,q=matched(a,b)
            for k,spots in enumerate(near):
                for sx,sy in spots-[c,r]:
                    if -4<sx<p.shape[2]+4 and -4<sy<p.shape[1]+4:
                        yy,xx=np.ogrid[:p.shape[1],:p.shape[2]]
                        hole=(yy-sy)**2+(xx-sx)**2<3.1**2
                        p[k,hole]=q[k,hole]=0
            cutout=np.s_[:,y-r:y-r+side,x-c:x-c+side]
            yield y,x,p[cutout],q[cutout],stats

def encode_samples(p,q):
    w=np.where(q>.01,np.minimum(.32,q),0)
    s=np.rint(204.*np.clip(p,-4.5,4.5)*w)
    v=np.where(w>0,np.maximum(1,np.rint(3200.*w*w)),0.)
    assert np.isfinite(s).all() and abs(s).max()<=294 and v.max()<=328
    return np.stack([s,v],axis=-1).astype(np.int16)

def prepare(f,rank):
    data=np.empty((*f.a.shape,2),'i2')
    diag=[]
    for y,x,p,q,st in tiles(f,rank):
        data[:,y:y+p.shape[1],x:x+p.shape[2]]=encode_samples(p,q)
        if x==0:print('row',y,st['rank'],time.ctime(),flush=True)
        diag.append(dict(x=x,y=y,**st))
    return data,pd.DataFrame(diag)

def offsets(f,grid,x,x1,y,y1,reverse):
    centers=np.tile([(x1+x-1)*.5,(y1+y-1)*.5],(len(grid),1))
    xy,_=f.tracks(centers,*grid.T)
    if reverse:
        uv=f.ref.all_pix2world(centers[:1]+[f.x,f.y],0)
        fixed=np.stack([g.all_world2pix(uv,0,quiet=True) for g in f.w])-[f.x,f.y]
        xy=2.*fixed-xy
    d=np.ascontiguousarray(np.rint((xy-centers).transpose(1,0,2)),dtype=np.int32)
    assert np.max(abs(d))<800
    return d

def stack(f,data,grid,reverse=False,side=276,workers=2):
    proc=compiled()
    n,h,w,_=data.shape
    assert data.flags.c_contiguous and data.dtype==np.int16 and len(f.t)==n
    scale=np.sqrt(3200.)/204.
    if n>99:
        assert n==173
        assert data.min()>=-162 and data.max()<=177
        scale=np.sqrt(1720.)/112.
    best=np.zeros((h,w),'f4')
    ix=np.full((h,w),-1,'i4')
    need=int(np.ceil(.61*n))
    def work(bounds,d):
        x,x1,y,y1=bounds
        if stop():raise SystemExit
        rc=proc(data.ctypes.data,n,h,w,len(grid),d.ctypes.data,x,x1,y,y1,need,
                best.ctypes.data,ix.ctypes.data)
        if rc:raise ValueError(rc)
        print('tile',reverse,x,y,round(float(best[y:y1,x:x1].max()**.5*scale),3),time.ctime(),flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tasks=[]
        for y in range(0,h,side):
            for x in range(0,w,side):
                if stop():raise SystemExit
                if len(tasks)>=workers+1:tasks.pop(0).result()
                bounds=(x,min(w,x+side),y,min(h,y+side))
                d=offsets(f,grid,*bounds,reverse)
                tasks.append(pool.submit(work,bounds,d))
        for task in tasks:task.result()
    return np.sqrt(best)*scale,ix
def verify():
    from k2_search import search
    f=Field(paths=[p for p in visits() if p.exists()][:14],rect=np.s_[148:276,268:524],curve=spline())
    p,q,_=process(f.a,5)
    grid=bank(f)
    data=encode_samples(p,q)
    for reverse in [False,True]:
        a,i=stack(f,data,grid,reverse,side=128)
        b,j=search(f,p,q,grid,reverse,block=128,minimum=.61)
        for u in np.argsort(a.ravel())[-3:]:
            y,x=np.unravel_index(u,a.shape)
            d=offsets(f,grid,128*(x//128),128*(x//128+1),0,128,reverse)[i[y,x]]
            sx,sy=d.T+[ [x],[y] ]
            keep=(sx>=0)&(sx<a.shape[1])&(sy>=0)&(sy<a.shape[0])
            s,w=data[np.nonzero(keep)[0],sy[keep],sx[keep]].sum(axis=0)
            assert abs(a[y,x]-s/204./np.sqrt(w/3200.))<1e-5
        ok=(b>2.5)
        print(reverse,len(grid),ok.sum(),np.quantile(abs(a[ok]-b[ok]),[.5,.99,1.]),np.mean(i[ok]==j[ok]))
        assert np.median(abs(a[ok]-b[ok]))<.03
def launch():
    deep.mkdir(exist_ok=True)
    paths=visits()
    assert len(paths)==95
    assert all(x.is_file() for x in paths)
    f=Field(paths=paths,curve=spline())
    assert len(f.t)==95
    a=pd.DataFrame(dict(index=[int(x.stem) for x in paths],tdb=f.t))
    a.to_csv(deep/'epochs.csv',index=False)
    grid=bank(f,1.5)
    pd.DataFrame(grid,columns=['rho','prograde','normal']).to_csv(deep/'grid.csv',index=False)
    print('begin',len(grid),len(f.t),np.ptp(f.t),time.ctime(),flush=True)
    data,diag=prepare(f,16)
    del f.a
    gc.collect()
    diag.to_csv(deep/'diag.csv',index=False)
    for reverse in [False,True]:
        stem='reverse' if reverse else 'forward'
        path=deep/(stem+'.csv')
        if path.exists():continue
        b,idx=stack(f,data,grid,reverse)
        a=peaks(b,idx,grid,5.5)
        print(stem,len(a),[(c,int(sum(a.score>=c))) for c in [6,6.5,7,8,9]],time.ctime(),flush=True)
        print(a.head(10).round(3).to_string(index=False),flush=True)
        a.to_csv(path,index=False)
def monitor():
    deadline=time.monotonic()+5500
    while not stop() and time.monotonic()<deadline:
        missing=[p.stem for p in visits() if not p.exists()]
        if not missing:return launch()
        print('waiting',missing,time.ctime(),flush=True)
        time.sleep(71)
if __name__=='__main__':
    if '--test' in sys.argv:verify()
    elif '--monitor' in sys.argv:monitor()
    else:launch()
