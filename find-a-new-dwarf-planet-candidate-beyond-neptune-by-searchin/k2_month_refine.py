"""Optimize the detector position, range and two transverse rates over 173 visits."""
from k2_month import *
from k2_dense_refine import patches
def vector(f,a):
    rho=a.rho.to_numpy()
    speed=a[['prograde','normal']].to_numpy()
    ra,dec=f.ref.all_pix2world(a[['x','y']].to_numpy()+[f.x,f.y],0).T
    ray=vec(ra,dec)
    r=norm(ray*rho[:,None]+f.obs[f.id])
    v=speed*np.sqrt(SYSTEM/r)[:,None]
    return np.c_[1./rho,v/rho[:,None]],ray
def physical(f,w,ray):
    rho=1./np.maximum(w[:,0],1.e-5)
    r=norm(ray*rho[:,None]+f.obs[f.id])
    vel=w[:,1:]*(rho*np.sqrt(r/SYSTEM))[:,None]
    return np.c_[rho,vel]
def allowed(v):
    return (v[:,0]>=44.)&(v[:,0]<=350.)&(v[:,1]>0.)&(norm(v[:,1:])**2<1.98)
def derivatives(f,a,xy,sign):
    w,ray=vector(f,a)
    inv=np.linalg.inv(metric(f)).T
    cols=[]
    scale=.0005
    for k in range(3):
        state=physical(f,w+scale*inv[k],ray)
        assert np.all(norm(state[:,1:])**2<2.)
        dest=a.copy()
        dest[['rho','prograde','normal']]=state
        z,_=traces(f,dest,sign<0)
        cols.append((z-xy)/scale)
    basis=np.stack(cols,axis=-1)
    basis-=basis.mean(axis=0,keepdims=True)
    return w,ray,inv,basis
def fit(f,table,a,maps,u,reverse):
    xy,_=traces(f,a,reverse)
    w,ray,inv,basis=derivatives(f,a,xy,-1 if reverse else 1)
    params=np.zeros((len(a),5))
    def shift(p):
        return p[None,:,:2]+np.einsum('tnij,nj->tni',basis,p[:,2:])
    def merit(p):
        offset=shift(p)
        signal,weight=photometry(maps,u+offset)
        valid=(abs(offset).max(axis=(0,2))<=4.)&(abs(p).max(axis=1)<=1.25)
        valid&=allowed(physical(f,w+p[:,2:]@inv,ray))
        return np.where(valid,combine(signal,weight),-np.inf)
    value=merit(params)
    direct=value.copy()
    for step in [.375,.1875,.09375,.046875]:
        for j in (0,1,2,3,4,1,0,3,2):
            if stop():raise SystemExit
            q=params.copy()
            q[:,j]+=step
            plus=merit(q)
            q[:,j]-=2.*step
            minus=merit(q)
            up=(plus>minus)&(plus>value)
            down=(minus>=plus)&(minus>value)
            params[up,j]+=step
            params[down,j]-=step
            value=np.where(up,plus,np.where(down,minus,value))
    offset=shift(params)
    values=physical(f,w+params[:,2:]@inv,ray)
    assert allowed(values).all()
    b=a.copy()
    b[['x','y']]=a[['x','y']].to_numpy()+offset[f.id]
    b[['rho','prograde','normal']]=values
    dest,state=traces(f,b,reverse)
    z,weight=photometry(maps,u+dest-xy)
    score=combine(z,weight)
    out=b.rename(columns={'score':'integer'})
    out['direct']=direct
    out['linear']=value
    out['score']=score
    out['max_error']=norm(dest-xy-offset).max(axis=0)
    out['valid']=(weight>0.).sum(axis=0)
    out['positive']=((weight>0.)&(z>0.)).sum(axis=0)
    for j,ii in enumerate(np.array_split(np.arange(len(f.t)),4)):
        out[f'q{j}']=combine(z[ii],weight[ii])
    for g in 'GHEFL':
        ii=(table.group==g).to_numpy()
        out[g]=combine(z[ii],weight[ii])
    out['weakest']=out[['q0','q1','q2','q3']].min(axis=1)
    remain=weight.copy()
    ii=np.argpartition(np.clip(z,-4.5,4.5)*weight,-6,axis=0)[-6:]
    np.put_along_axis(remain,ii,0.,axis=0)
    out['trimmed']=combine(z,remain)
    if not reverse:
        out[['state_'+c for c in cols]]=state
        out['epoch']=f.epoch-out.rho/C
    return out,z,weight
def extract(t,f,a,reverse):
    xy,_=traces(f,a,reverse)
    cache=np.empty((2,len(t),len(a),11,11),'f4')
    centers=np.empty_like(xy)
    for g in 'GHEFL':
        block,ii=original(g,t)
        print('patches',g,time.ctime(),flush=True)
        pieces,pos=patches(block,xy[ii],rank=16 if g=='L' else 7,r=5)
        cache[:,ii]=pieces
        centers[ii]=pos
        del block,pieces
        gc.collect()
    return cache,centers
def refine_month(name,folder=longdir):
    reverse=name=='reverse'
    t=pd.read_csv(folder/'epochs.csv')
    f=geometry(t)
    a=pd.read_csv(folder/(name+'.csv'))
    a['trial']=np.arange(1,len(a)+1)
    print(name,'original',len(a),time.ctime(),flush=True)
    # Use a cap to bound the in-memory footprint of 11x11 patches.
    a=a.iloc[:1500].copy()
    maps,u=extract(t,f,a,reverse)
    results=[];signals=[];weights=[]
    for k in range(0,len(a),180):
        sl=slice(k,k+180)
        d,z,w=fit(f,t,a.iloc[sl].copy(),maps[:,:,sl],u[:,sl],reverse)
        print('batch',k,round(float(d.score.max()),3),round(float(d.max_error.max()),4),time.ctime(),flush=True)
        results.append(d);signals.append(z);weights.append(w)
    r=pd.concat(results,ignore_index=True)
    summary(r)
    r.to_csv(folder/(name+'-refined.csv'),index=False)
    np.savez_compressed(folder/(name+'-series.npz'),signal=np.concatenate(signals,axis=1),
                      weight=np.concatenate(weights,axis=1))
def monitor_month():
    end=time.monotonic()+150.*60.
    for name in ['forward','reverse']:
        while not stop() and time.monotonic()<end and not (longdir/(name+'.csv')).is_file():time.sleep(42)
        if stop() or time.monotonic()>=end:return
        if (longdir/(name+'-refined.csv')).is_file():continue
        refine_month(name)
        gc.collect()
if __name__=='__main__':
    if '--monitor' in sys.argv:monitor_month()
    else:refine_month(sys.argv[1])
