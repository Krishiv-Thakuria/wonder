"""Cover the curved K2 parallax paths by distance and two transverse velocities."""
from k2_349 import *
from k2_dense_refine import traces,photometry,combine,ranker,summary
from k2_dense import encode_samples,offsets,tiles,ct,subprocess,peaks,ThreadPoolExecutor,gc
from scipy.stats import qmc
from scipy.spatial import cKDTree
longdir=base/'month'
longdata=Path('measurements/k2-test/month')
def records():
    info=[]
    for g in 'GHEFL':
        for file in sorted(packets(g)):
            with np.load(file,allow_pickle=False) as z:
                info.append(dict(group=g,index=int(file.stem),tdb=float(z['tdb']),
                        frame=str(z['filename']),quality=int(z['quality']),digest=str(z['sha256'])))
    d=pd.DataFrame(info).sort_values('tdb').reset_index(drop=True)
    assert len(d)==173 and d['index'].nunique()==len(d)
    return d
def geometry(table,folder=longdir):
    if (folder/'headers.npz').is_file():
        with np.load(folder/'headers.npz',allow_pickle=False) as d:
            assert np.array_equal(d['index'],table['index'].to_numpy())
            hs=[fits.Header.fromstring(v) for v in d['header'].tolist()]
        f=Field.__new__(Field)
        f.w=[wcs(h) for h in hs]
        f.x,f.y=12,20
        f.id=len(table)//2
        f.t=table.tdb.to_numpy()
        f.epoch=f.t[f.id]
        f.ref=f.w[f.id]
        f.center=np.array([561.5,531.5])
        f.axis=basis(vec(*f.ref.all_pix2world([f.center],0)[0]))
        f.dt=f.t-f.epoch
        curve=spline()
        f.obs=curve(f.t)
        f.vel=curve(f.epoch,1)
        f.delta=f.obs-f.obs[f.id]
        return f
    paths={int(p.stem):p for g in 'GHEFL' for p in packets(g)}
    i=len(table)//2
    curve=spline()
    f=Field(paths=[paths[table['index'][i]]],curve=curve)
    assert abs(f.t[0]-table.tdb[i])<1.e-8
    del f.a
    f.t=table.tdb.to_numpy()
    f.id=i
    f.dt=f.t-f.epoch
    f.obs=curve(f.t)
    f.delta=f.obs-f.obs[i]
    f.w=[]
    headers=[]
    for k in table['index']:
        with np.load(paths[k],allow_pickle=False) as d:
            headers.append(str(d['header']))
            f.w.append(wcs(fits.Header.fromstring(headers[-1])))
    np.savez_compressed(folder/'headers.npz',index=table['index'].to_numpy(),header=np.array(headers))
    return f

def metric(f):
    # Linearized displacement in two tangent-plane coordinates. The constant
    # component can be absorbed by shifting the search anchor. QR gives a
    # 3D metric for RMS distance between complete tracks, in Kepler pixels.
    pro=unit(np.cross(EQ2ECL[2],f.axis[2]))
    up=np.cross(f.axis[2],pro)
    a=np.stack([-f.delta,f.dt[:,None]*pro,f.dt[:,None]*up])@np.stack([pro,up]).T
    a-=a.mean(axis=1,keepdims=True)
    a=a.reshape(3,-1).T*AS/3.98/np.sqrt(len(f.t))
    return np.linalg.qr(a,mode='r')
def cloud(f,low,high,seed,count=18):
    # Sample inverse range uniformly. The prograde and out-of-plane
    # components are in units of local circular speed.
    a=qmc.Sobol(3,scramble=True,seed=seed).random_base2(count)
    inv=1./high+(1./low-1./high)*a[:,0]
    row=np.stack([1./inv,.33+.99*a[:,1],1.54*a[:,2]-.77],axis=1)
    row=row[norm(row[:,1:])**2<1.88]
    rho=row[:,0]
    pos=rho[:,None]*f.axis[2]+f.obs[f.id]
    v=row[:,1:]*np.sqrt(SYSTEM/norm(pos))[:,None]
    x=np.column_stack([np.ones(len(v)),v])/rho[:,None]
    return row,x@metric(f).T
def cover(f,low=53.,high=260.,step=.98,save=False):
    row,y=cloud(f,low,high,91271)
    # Nearest point on either of two half-offset cubic grids.
    x=y/step
    a=np.rint(x)
    b=np.floor(x)+.5
    key=np.where((norm(x-a)<norm(x-b))[:,None],a,b)
    dist=norm(x-key)
    order=np.argsort(dist)
    _,j=np.unique(key[order],axis=0,return_index=True)
    ix=order[j]
    grid=row[ix]
    other,loc=cloud(f,low,high,385,15)
    err,best=cKDTree(y[ix]).query(loc)
    print('grid',low,high,step,len(grid),'estimated RMS quantiles',
          np.quantile(err,[.5,.9,.99,1.]).round(4),flush=True)
    if save:
        pd.DataFrame(grid,columns=['rho','prograde','normal']).to_csv(longdir/'grid.csv',index=False)
        np.savez_compressed(longdir/'coverage.npz',sample=other,error=err,index=best)
    return grid,other,err,best
def survey():
    longdir.mkdir(exist_ok=True)
    t=records()
    t.to_csv(longdir/'epochs.csv',index=False)
    f=geometry(t)
    print('span',len(t),f.t[0],f.epoch,f.t[-1],flush=True)
    for step in [1.18,.98,.8]:
        for low in [48.,60.,75.]:
            cover(f,low,step=step)
if __name__=='__main__' and '--survey' in sys.argv:survey()

def quantize(p,q):
    w=np.where(q>.01,np.minimum(.32,q),0.)
    x=np.rint(112.*np.clip(p,-4.5,4.5)*w)
    y=np.where(w>0.,np.maximum(1.,np.rint(1720.*w*w)),0.)
    assert np.isfinite(x).all() and abs(x).max()<=162 and y.max()<=177
    return np.stack([x,y],axis=-1).astype(np.int16)
def original(group,table):
    f=Field(paths=packets(group),curve=spline())
    row=table.index[table.group==group].to_numpy()
    # series() orders by filenames, including three-digit indices.
    order=row[np.argsort(table['index'].to_numpy()[row].astype(str))]
    assert np.allclose(f.t,table.tdb.to_numpy()[order],atol=1.e-8,rtol=0.)
    return f,order
def data173(table):
    out=np.empty((173,1024,1100,2),'i2')
    stats=[]
    for g in 'GHEFL':
        f,ii=original(g,table)
        print('reduce',g,len(ii),time.ctime(),flush=True)
        for y,x,p,q,st in tiles(f,16 if g=='L' else 7):
            _,h,w=p.shape
            out[ii,y:y+h,x:x+w]=quantize(p,q)
            stats.append(dict(x=x,y=y,group=g,**st))
        del f
        gc.collect()
    pd.DataFrame(stats).to_csv(longdir/'diag.csv',index=False)
    return out
def bench(f,grid,other,err,best):
    rng=np.random.default_rng(4792)
    ix=rng.choice(len(other),512,replace=False)
    a=other[ix];b=grid[best[ix]]
    c=np.c_[rng.uniform(180.,1050.,len(a)),rng.uniform(130.,890.,len(a))]
    u=f.tracks(c,*a.T)[0]
    v=f.tracks(c,*b.T)[0]
    dif=u-v
    dif-=dif.mean(axis=0,keepdims=True)
    rms=np.sqrt((dif**2).sum(axis=2).mean(axis=0))
    print('real projection errors',np.quantile(rms,[.5,.9,.99,1.]),flush=True)
    pd.DataFrame(dict(at=ix,x=c[:,0],y=c[:,1],linear=err[ix],rms=rms)).to_csv(longdir/'exact.csv',index=False)
def execute():
    from k2_dense import stack
    longdir.mkdir(exist_ok=True)
    t=records()
    t.to_csv(longdir/'epochs.csv',index=False)
    f=geometry(t)
    grid,other,e,best=cover(f,48.,step=.98,save=True)
    bench(f,grid,other,e,best)
    if stop():return
    data=data173(t)
    for reverse in [False,True]:
        name='reverse' if reverse else 'forward'
        output=longdir/(name+'.csv')
        if output.is_file():continue
        print('start',name,time.ctime(),flush=True)
        vals,keys=stack(f,data,grid,reverse=reverse)
        a=peaks(vals,keys,grid,5.6)
        print('peaks',name,len(a),[(cut,sum(a.score>cut)) for cut in [6.,6.5,7.,7.5,8.]],flush=True)
        print(a.head(12).round(3).to_string(index=False),flush=True)
        a.to_csv(output,index=False)
if __name__=='__main__' and '--search' in sys.argv:execute()
