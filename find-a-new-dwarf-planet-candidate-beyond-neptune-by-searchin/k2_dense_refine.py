"""Retest quantized peaks with interpolated WCS tracks and independent time partitions."""
from k2_dense import *
from scipy.ndimage import map_coordinates
from sky import elements

def traces(f,z,back=False):
    x=z[['x','y']].to_numpy()
    xy,state=f.tracks(x,*z[['rho','prograde','normal']].to_numpy().T)
    if back:
        radec=f.ref.all_pix2world(x+[f.x,f.y],0)
        fixed=np.stack([w.all_world2pix(radec,0,quiet=True) for w in f.w])-[f.x,f.y]
        xy=2*fixed-xy
    return xy,state

def patches(f,xy,rank=16,r=4):
    n,m,_=xy.shape
    assert len(f.t)==n
    pts=xy.round().astype(np.int32)
    out=np.zeros((2,n,m,2*r+1,2*r+1),'f4')
    for y,x,p,q,stats in tiles(f,rank):
        h,w=p.shape[1:]
        good=(pts[:,:,0]>=x-r)&(pts[:,:,0]<x+w+r)&(pts[:,:,1]>=y-r)&(pts[:,:,1]<y+h+r)
        i,j=np.nonzero(good)
        if not len(i):continue
        yy,xx=np.mgrid[-r:r+1,-r:r+1]
        row=pts[i,j,1,None,None]+yy-y
        col=pts[i,j,0,None,None]+xx-x
        keep=(row>=0)&(row<h)&(col>=0)&(col<w)
        k,a,b=np.nonzero(keep)
        idx=(i[k],j[k],a,b)
        src=(i[k],row[k,a,b],col[k,a,b])
        out[0][idx]=p[src]
        out[1][idx]=q[src]
        if x==0:print('retest',y,time.ctime(),flush=True)
    return out,xy-pts+r

def photometry(maps,u):
    n,k,_=u.shape
    x,y=u.transpose(2,0,1)
    p=np.stack([np.broadcast_to(np.arange(n)[:,None],(n,k)),np.broadcast_to(np.arange(k),(n,k)),y,x])
    signal=map_coordinates(maps[0],p,order=1)
    w=map_coordinates(maps[1],p,order=1)
    w=np.where(w>.01,np.minimum(.32,w),0.)
    return signal,w
def combine(z,w):
    return (np.clip(z,-4.5,4.5)*w).sum(axis=0)/np.maximum(1.e-6,norm(w.T))

def optimize(maps,xy,t):
    dt=(t-t[len(t)//2])/(np.ptp(t)/2.)
    def evaluate(x):
        u=xy+x[None,:,:2]+dt[:,None,None]*x[None,:,2:]
        a,w=photometry(maps,u)
        return combine(a,w)
    pars=np.zeros((xy.shape[1],4))
    value=evaluate(pars)
    for step in [.5,.25,.125,.0625]:
        for axis in [0,1,2,3,2,3,1,0]:
            cand=pars.copy()
            cand[:,axis]+=step
            p=evaluate(cand)
            cand[:,axis]-=2*step
            m=evaluate(cand)
            up=(p>m)&(p>value)&(pars[:,axis]+step<=1.5)
            down=(m>=p)&(m>value)&(pars[:,axis]-step>=-1.5)
            pars[up,axis]+=step
            pars[down,axis]-=step
            value=np.where(up,p,np.where(down,m,value))
    u=xy+pars[None,:,:2]+dt[:,None,None]*pars[None,:,2:]
    return pars,u

def ranker(maps,u,t):
    a,b=photometry(maps,u)
    start=combine(a,b)
    pars,xy=optimize(maps,u,t)
    z,w=photometry(maps,xy)
    n=len(t)
    result=pd.DataFrame(pars,columns=['dx','dy','sx','sy'])
    result['direct']=start
    result['score']=combine(z,w)
    result['valid']=(w>0).sum(axis=0)
    result['positive']=((w>0)&(z>.45)).sum(axis=0)
    for j,ii in enumerate(np.array_split(np.arange(n),4)):
        result[f'q{j}']=combine(z[ii],w[ii])
    for j in (0,1):
        result[f'interleave{j}']=combine(z[j::2],w[j::2])
    strongest=np.argpartition(np.clip(z,-4.5,4.5)*w,-4,axis=0)[-4:]
    remain=w.copy()
    np.put_along_axis(remain,strongest,0.,axis=0)
    result['trimmed']=combine(z,remain)
    result['weakest']=result[['q0','q1','q2','q3']].min(axis=1)
    return result,z,w

def select(f,rows,maps,u):
    results=[]
    signals=[]
    weights=[]
    for k in range(0,len(rows),400):
        stop1=min(k+400,len(rows))
        if stop():raise SystemExit
        a,z,w=ranker(maps[:,:,k:stop1],u[:,k:stop1],f.t)
        results.append(a);signals.append(z);weights.append(w)
        print('refit',stop1,round(a.score.max(),3),time.ctime(),flush=True)
    r=pd.concat(results,ignore_index=True)
    d=pd.concat([rows.rename(columns={'score':'integer'}).reset_index(drop=True),r],axis=1)
    return d,np.concatenate(signals,axis=1),np.concatenate(weights,axis=1)
def summary(d):
    show=['trial','x','y','rho','integer','direct','score','valid','positive','trimmed','weakest','q0','q1','q2','q3']
    print('above',[(v,int((d.score>v).sum()),int(((d.score>v)&(d.weakest>1.)).sum())) for v in [6.,7.,8.,9.]],flush=True)
    print(d.nlargest(12,'score')[show].round(2).to_string(index=False),flush=True)
    print('repeated in quarters',flush=True)
    print(d[d.weakest>1.4].nlargest(10,'trimmed')[show].round(2).to_string(index=False),flush=True)
def inspect(batch='forward',trial=False):
    back=batch=='reverse'
    if trial:
        paths=[p for p in visits() if int(p.stem) not in [1618,1627,1635,1644]]
        f=Field(paths=paths,rect=np.s_[148:404,396:652],curve=spline())
        d=pd.read_csv(lead/'original-91.csv').head(170)
    else:
        f=Field(paths=visits(),curve=spline())
        d=pd.read_csv(deep/(batch+'.csv'))
        assert len(f.t)==95
    d['trial']=np.arange(1,len(d)+1)
    print('refining',batch,len(d),time.ctime(),flush=True)
    if len(d)>6200:raise ValueError('subdivide before patch storage')
    xy,state=traces(f,d,back)
    maps,u=patches(f,xy)
    del f.a
    ans,z,w=select(f,d,maps,u)
    summary(ans)
    if trial:
        if '--save' in sys.argv:ans.to_csv(lead/'refined-91.csv',index=False)
    else:
        ans.to_csv(deep/(batch+'-refined.csv'),index=False)
        np.savez_compressed(deep/(batch+'-series.npz'),w=w,signal=z)
    return ans

if __name__=='__main__':
    if '--test' in sys.argv:inspect(trial=True)
    else:
        for label in sys.argv[1:]:inspect(label)
