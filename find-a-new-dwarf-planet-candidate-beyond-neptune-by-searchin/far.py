"""A long-distance search with an explicit radial velocity prior."""
import time,argparse
import numpy as np,pandas as pd
from sky import DATA,rows,norm,dot,unit,AS,C,SYSTEM,stations
from tracks import tracklets,reflex
from triples import Link,fg,rates
from lone import singles,follow
from pivot import Pivot

TAG='far'
def prepare():
    f=DATA/TAG
    f.mkdir(exist_ok=True)
    a=rows()
    d,ix=tracklets(a,distant=True)
    usable=(d.rms<.42)&(d.mag>0)&(d.mag<30)&~d.code.isin(['333','C51'])&d.mjd.between(48000,61500)
    usable&=d.code.isin([s.decode() for s in stations()])
    d=d[usable].reset_index(drop=True)
    print('before motion',len(d),flush=True)
    near=[reflex(d.iloc[k:k+4000],110,2050) for k in range(0,len(d),4000)]
    b=pd.concat(near,ignore_index=True)
    k=singles(a)
    c=pd.DataFrame.from_records(a[k])
    for col in ['name','code']: c[col]=c[col].str.decode('ascii').str.strip()
    c['n']=1
    c['start']=len(ix)+np.arange(len(c))
    c['err']=np.inf
    c['vx']=c['vy']=c['hours']=0.
    c['rmin'],c['rmax']=110.,2050.
    s=pd.concat([b,c],ignore_index=True)
    s['orig']=np.arange(len(s))
    print('visits',len(s),'multi',len(b),'very short',sum(b.hours<=.06),'unique stations',s.code.nunique(),flush=True)
    print(s.code.value_counts().head(10),flush=True)
    s.to_csv(f/'selected.csv',index=False)
    np.save(f/'obsid.npy',np.r_[ix,k])

class LongRange(Pivot):
    floor=140.
    ceiling=2000.
    def pairs(self,j,min_days=110):
        # The chord and relative velocity bounds use a lower range that
        # accounts for up to 11,000 days of radial motion.
        k=np.asarray(self.tree.query_ball_point(self.u[j],.213))
        dt=abs(self.t[k]-self.t[j])
        keep=(dt>min_days)&(dt<11000)&(abs(self.m[k]-self.m[j])<=1.75)
        k,dt=k[keep],dt[keep]
        if not len(k):return k
        U=self.u[k]-self.u[j]
        O=self.o[k]-self.o[j]
        O-=dot(O,self.u[j])[:,None]*self.u[j]
        lower=np.maximum(110.,np.maximum(self.lo[j],self.lo[k])-.0025*dt-2)
        upper=np.minimum(self.hi[j],self.hi[k])+.0025*dt+2
        lower=np.maximum(lower,self.floor-.0025*dt-2)
        d=np.clip(-dot(U,O)/np.maximum(dot(U,U),1e-22),lower,upper)
        keep=(upper>lower)&(norm(d[:,None]*U+O)<np.sqrt(2*SYSTEM/lower)*dt*1.25+.025)
        return k[keep]

def initialize(tag=TAG):
    d=pd.read_csv(DATA/tag/'selected.csv',dtype={'name':str,'code':str},keep_default_na=False,low_memory=False)
    d.loc[d.n==1,'hours']=.5
    return LongRange(d)

def estimate():
    q=initialize()
    rng=np.random.default_rng(8378)
    n=[]
    for j in rng.choice(len(q.t),size=1600,replace=False):
        a=q.pairs(j)
        b=np.sum(q.t[a]<q.t[j])
        n.append(int(b*(len(a)-b)))
    print('anticipated',np.mean(n)*len(q.t),'median/90/99/max',np.percentile(n,[50,90,99,100]))

def compile_filter():
    import ctypes as ct,subprocess
    out=DATA/'far.so'
    subprocess.run(['c++','-std=c++17','-shared','-fPIC','-O3','far.cpp','-o',out],check=True)
    f=ct.CDLL(str(out.resolve())).coarse
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[arr,arr,ct.c_int64,ct.c_int64,ct.c_double,ct.c_double,ct.c_double,
                np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS'),ct.c_int64]
    f.restype=ct.c_int64
    return f

def cross(x,y):
    return x[...,0]*y[...,1]-x[...,1]*y[...,0]

def motion(q,j,i,k):
    """Fit range and radial velocity subject to a weak Gaussian prior.

    Range rate is least constrained for short arcs at large distance.
    On a straight-line pass the two endpoint estimates of transverse velocity
    give two constraints. Eliminate range, regularize the orthogonal component
    by a velocity prior, update the light times and repeat with two-body f,g.
    """
    if not len(i):return
    B=q.b[j]
    lj=q.o[j]@B.T
    idx=np.column_stack([i,k])
    t=q.t[idx]-q.t[j]
    o=q.o[idx]@B.T
    u=q.u[idx]@B.T
    h=u[:,:,:2]/u[:,:,2:]
    D=h[:,0]-h[:,1]
    A=o[:,:,:2]-h*o[:,:,2:]
    f,g=np.ones_like(t),t.copy()
    for step in range(6):
        L=h[:,0]*(f[:,0]/g[:,0])[:,None]-h[:,1]*(f[:,1]/g[:,1])[:,None]
        T=(A-f[:,:,None]*lj[None,None,:2])/g[:,:,None]
        R=T[:,1]-T[:,0]
        ll=dot(L,L).clip(1.e-32)
        z0=dot(L,R)/ll
        radius=z0.clip(q.floor,q.ceiling)
        # The two estimates share the middle position. For slope differences
        # the coefficient on it is 1/g0-1/g1.
        sigma=.22/AS*radius*np.sqrt(np.sum(g**-2,axis=1)+(1/g[:,0]-1/g[:,1])**2)
        scale=np.sqrt(SYSTEM/(3*radius))
        det=cross(L,D)
        vz=det*cross(L,R)/(det*det+ll*(sigma/scale)**2)
        z=z0-vz*dot(L,D)/ll
        xy=T+h*(f*z[:,None]/g+vz[:,None])[:,:,None]
        vel=np.sum(xy*g[:,:,None]**2,axis=1)/np.sum(g*g,axis=1)[:,None]
        r=lj[:2]@B[:2]+z[:,None]*B[2]
        v=vel@B[:2]+vz[:,None]*B[2]
        ok=(z>q.floor)&(z<q.ceiling)&(dot(v,v)*norm(r)<1.999999*SYSTEM)
        if not step:q.counts[1]+=int(ok.sum())
        if not ok.any():return
        if not ok.all():
            r,v,idx,t,h,D,A,z=[a[ok] for a in [r,v,idx,t,h,D,A,z]]
        dt=t-(norm(r[:,None]+t[:,:,None]*v[:,None]-q.o[idx])-(z-lj[2])[:,None])/C
        f,g,fd,gd=fg(dt,r[:,None,:],v[:,None,:])
    q.counts[2]+=len(z)
    r2=r[:,None]*f[:,:,None]+v[:,None]*g[:,:,None]
    v2=r[:,None]*fd[:,:,None]+v[:,None]*gd[:,:,None]
    sep=norm(unit(r2-q.o[idx])-q.u[idx])*AS
    d=rates(r,v,q.o[j],q.od[j],np.broadcast_to(B[:2],(len(z),2,3)))-q.vel[j]
    errs=[norm(d)/q.err[j]]
    for b in range(2):
        n=idx[:,b]
        d=rates(r2[:,b],v2[:,b],q.o[n],q.od[n],q.b[n,:2])-q.vel[n]
        errs.append(norm(d)/q.err[n])
    e=np.column_stack(errs)
    match=(e.max(axis=1)<3.3)&(sep.max(axis=1)<1.3)
    q.counts[3]+=match.sum()
    for n in np.flatnonzero(match):
        i,k=idx[n]
        yield [i,j,k,q.t[j]-(z[n]-lj[2])/C,np.sum(e[n]**2),sep[n].max(),
               np.median(q.m[[i,j,k]])-10*np.log10(z[n]),*r[n],*v[n]]

def screen(q,j,a,b):
    if not len(a) or not len(b):return
    def pack(i):
        return np.ascontiguousarray(np.column_stack([q.endpoints(j,i),1/(q.t[i]-q.t[j])]))
    n=q.fn(pack(a),pack(b),len(a),len(b),SYSTEM,q.floor,q.ceiling,q.buf,len(q.buf))
    if n<0:
        m=len(a)//2
        if not m:raise OverflowError('dense batch')
        yield from screen(q,j,a[:m],b)
        yield from screen(q,j,a[m:],b)
        return
    q.trials+=len(a)*len(b)
    q.counts[0]+=n
    if n:
        l,r=np.divmod(q.buf[:n],len(b))
        yield from motion(q,j,a[l],b[r])

def seed():
    q=initialize()
    q.fn=compile_filter()
    q.buf=np.empty(120000,dtype='i8')
    q.trials=0
    start=time.monotonic()
    cols=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']
    for n in range(0,len(q.t),500):
        target=DATA/TAG/f'batch{n}.csv'
        if target.exists():continue
        out=[]
        for j in range(n,min(n+500,len(q.t))):
            ii=q.pairs(j)
            past=ii[q.t[ii]<q.t[j]]
            future=ii[q.t[ii]>q.t[j]]
            out.extend(screen(q,j,past,future))
        tmp=target.with_suffix('.tmp')
        pd.DataFrame(out,columns=cols).to_csv(tmp,index=False)
        tmp.replace(target)
        print(n,q.trials,q.counts.tolist(),round(time.monotonic()-start,2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stage',choices=['all','prepare','seed','follow'],default='all')
    opt=p.parse_args()
    if opt.stage in ('all','prepare'):prepare()
    if opt.stage in ('all','seed'):seed()
    if opt.stage in ('all','follow'):follow(TAG)
