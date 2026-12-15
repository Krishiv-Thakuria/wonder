"""Screen three anonymous groups in distinct years using all six velocity components."""
from hsc_triplets import *
from ztf_tracks import coords
from ztf_sparse import seasons
from sky import observer,tdb
from season_fifth import initial,refine
import subprocess,ctypes as ct
work=ROOT/'parallax3'
keys3=['i','j','k']
def library(folder):
    folder.mkdir(exist_ok=True,parents=True)
    p=folder/'triples.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','parallax3.cpp','-o',p],check=True)
    fn=ct.CDLL(str(p.resolve())).triples
    fn.argtypes=[ct.c_void_p]*4+[ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*5
    fn.restype=ct.c_int
    return fn
def rates(x,center,site,sigma):
    u=vec(x.ra,x.dec)
    B=basis(vec(*center))
    tangent=basis(u)[:,:2,:]
    motion=np.einsum('ni,nij->nj',x[['vx','vy']].values,tangent)@B.T
    p=u@B.T
    true=(motion[:,:2]-p[:,:2]*motion[:,2:]/p[:,2:])/p[:,2:]
    t,j=np.unique(x.mjd,return_inverse=True)
    vel=(observer(t+.001,site)-observer(t-.001,site))@B.T/.002
    vel[:,:2]*=AS
    return np.ascontiguousarray(np.c_[true,vel[j],x.lever,np.maximum(sigma,x.rms)],dtype='f8')
def search(fn,d,own,center,site,folder,sigma=.18,low=36.,high=550.,span=3350.,Hlim=6.3,loss=31.):
    p=np.ascontiguousarray(coords(d,center,station=site),dtype='f8')
    v=rates(d,center,site,sigma)
    y=np.ascontiguousarray(seasons(d.mjd,center[0]),dtype='i4')
    assert np.all(np.diff(y)>=0) and np.all(np.diff(p[:,0])>=0)
    take=np.ascontiguousarray(own,dtype='i4')
    n=np.zeros(6,dtype='i8')
    temp=folder/'trial.part'
    try:
        code=fn(p.ctypes.data,v.ctypes.data,y.ctypes.data,take.ctypes.data,len(d),str(temp).encode(),n.ctypes.data,low,high,span,Hlim,loss)
        if code:raise RuntimeError((code,n))
        q=pd.read_csv(temp)
    finally:temp.unlink(missing_ok=True)
    return q,n
def translate(x,d,center,site):
    if not len(x):return x
    v=vec(d.ra,d.dec)
    u,ix=np.unique(d.mjd,return_inverse=True)
    t=tdb(u)[ix]
    o=observer(u,site)[ix]
    out=[]
    for j in range(0,len(x),2500):
        a=x.iloc[j:j+2500].copy()
        ii=a[keys3].to_numpy(int)
        init,epoch=initial(a,ii,center,v,o,t)
        states,rms=refine(init,t[ii]-epoch[:,None],o[ii],v[ii])
        keep=(rms<.46)&(norm(states[:,:3])>32)
        b=a[keep].copy()
        b['rms']=rms[keep]
        b['epoch']=epoch[keep]
        b[cols]=states[keep]
        b['radius']=norm(states[keep,:3])
        b['H']=np.median(d.V.values[ii[keep]],axis=1)-10*np.log10(b.radius)
        b['ids']=[' '.join(row) for row in d.id.to_numpy()[ii[keep]]]
        out.append(b)
    return pd.concat(out,ignore_index=True)
def subaru():
    folder=work/'subaru'
    fn=library(folder)
    d,_=get()
    p=select(d)
    p['id']=p.uid.astype(str)
    records=[]
    out=[]
    for center,x,owned in boxes(p):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        if np.ptp(x.mjd)<370.:continue
        q,n=search(fn,x,x.uid.isin(owned),center,'T09',folder)
        b=translate(q,x,center,'T09')
        records.append(dict(ra=center[0],dec=center[1],rows=len(x),refined=len(b),**dict(zip(['end','bound','third','window','orbit','motion'],n))))
        if len(b):
            out.append(b.assign(ra=center[0],dec=center[1]))
            print('center',center,len(x),n.tolist(),len(b),flush=True)
    y=pd.DataFrame(records)
    y.to_csv(folder/'fields.csv',index=False)
    print(len(y),y.sum().to_dict(),flush=True)
    if out:
        z=pd.concat(out,ignore_index=True)
        z.to_csv(folder/'seeds.csv.gz',index=False)
        print(z.nsmallest(4,'loss')[['ids','radius','H','loss']].round(4))
if __name__=='__main__':subaru()
