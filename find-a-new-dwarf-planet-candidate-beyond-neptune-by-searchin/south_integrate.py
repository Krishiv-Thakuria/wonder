"""Fast local foreground checks and direct numerical validation of each association."""
from south_elements import *
from sky import vec,observer,tdb,norm,earth
from orbit import gm,Fit,Gravity
import ctypes as ct,subprocess

def compile_code(p):
    p.mkdir(exist_ok=True,parents=True)
    lib=p/'integrate.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','south_integrate.cpp','-o',lib],check=True)
    f=ct.CDLL(str(lib.resolve())).scan
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_char_p,ct.c_double,ct.c_double]
    f.restype=ct.c_int
    return f

def ephemeris(start,n,h):
    w=1./(2.-np.cbrt(2.))
    t=start+np.arange(n)*h
    times=np.r_[(t[:,None]+np.array([0.,w,1.-w])*h).ravel(),start+n*h]
    bodies=np.empty((len(times),10,4),'f8')
    bodies[:,:,:3]=np.stack([planet(times,i) for i in [10,1,2,3,4,5,6,7,8,9]],axis=1)
    bodies[:,:,3]=gm
    return bodies,t

def prepare(d,epoch,step):
    v=vec(d.ra,d.dec)
    t=tdb(d.mjd.to_numpy())
    o=observer(d.mjd.to_numpy(),d.code.to_numpy())
    for h in [-step,step]:
        ix=np.flatnonzero((t<epoch) if h<0 else (t>=epoch))
        if not len(ix):continue
        b=(t[ix]-epoch)/h
        ii=np.argsort(b)
        ix=ix[ii]
        k=b[ii].astype(int)
        n=int(k.max()+1)
        a=np.searchsorted(k,np.arange(n+1))
        bodies,ts=ephemeris(epoch,n,h)
        grid=np.ascontiguousarray(np.column_stack([ts,np.full(n,h),earth(ts+h/2),a[:-1],a[1:]]),dtype='f8')
        queries=np.ascontiguousarray(np.column_stack([t[ix],o[ix],v[ix]]),dtype='f8')
        yield ix,bodies,grid,queries

def scan(fn,p,systems,tbl,window=22.,angular=.22):
    st=state(tbl)
    arrays=[]
    for ix,bodies,g,q in systems:
        path=p/'hits.part'
        try:
            status=fn(st.ctypes.data,len(st),bodies.ctypes.data,g.ctypes.data,len(g),q.ctypes.data,str(path).encode(),window,angular)
            if status:raise RuntimeError(status)
            a=pd.read_csv(path)
        finally:path.unlink(missing_ok=True)
        if len(a):
            a['object']=tbl.label.to_numpy()[a.particle]
            a['idx']=ix[a['query'].to_numpy()]
            a['H']=tbl.H.to_numpy()[a.particle]
            arrays.append(a)
    return pd.concat(arrays,ignore_index=True) if arrays else pd.DataFrame()

def check(d,tbl,h):
    if not len(h):return
    out=[]
    g=Gravity(min(d.mjd.min(),tbl.epoch.min())-10,max(d.mjd.max(),tbl.epoch.max())+5)
    for name,k in h.groupby('object'):
        if (ROOT/'halt').exists():break
        a=tbl[tbl.label==name]
        assert len(a)==1
        z=d.iloc[k.idx].copy()
        f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,.1,epoch=a.epoch.iloc[0])
        f.g=g
        u=f.evaluate(state(a)[0],f.t,f.obs)[0]
        z['gap']=AS*norm(u-vec(z.ra,z.dec))
        z['fast']=k.arcsec.to_numpy()
        z['label']=name
        out.append(z)
    if out:return pd.concat(out,ignore_index=True)

def controls(p):
    x=pd.read_csv('measurements/three-season-mixed/cybele.csv').assign(code='I41')
    y=pd.read_csv('measurements/southern-forecast/original.csv',dtype={'code':str})
    y=y[y.name.str.startswith('99581_')]
    z=pd.read_csv('measurements/three-season-mixed/known.csv').assign(code='I41')
    d=pd.concat([x[['code','ra','dec','mjd']],y[['code','ra','dec','mjd']],z[['code','ra','dec','mjd']]],ignore_index=True).drop_duplicates()
    fn=compile_code(p)
    a=read(limit=210000)
    a=a[a.label.isin(set(z.label.astype(str))|{'16882'})].copy()
    print(a[['label','epoch','a','e','H']].to_string(index=False))
    for step in (6.,4.,2.):
        q=list(prepare(d,a.epoch.iloc[0],step))
        t=scan(fn,p,q,a)
        print('step',step,'hits',len(t),'wanted',len(d),flush=True)
        if len(t):
            u=check(d,a,t)
            print(u.groupby('label').agg(n=('gap','size'),precise=('gap','max'),screen=('fast','max')).round(5))
            print('comparison',np.quantile(np.abs(u.gap-u.fast),[.5,.95,1.]))
if __name__=='__main__':controls(directory/'controls')
