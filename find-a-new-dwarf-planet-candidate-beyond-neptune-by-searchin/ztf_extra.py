"""Seek a fifth date in ZTF. Check the native predictions against Python."""
import argparse,time,subprocess,json,ctypes as ct
from pathlib import Path
import numpy as np,pandas as pd
from ztf_tracks import site,keys,root
from ztf_sweep import fields
from ztf_sparse import base,build as edge_build,run as search
from sky import vec,AS,norm,basis,observer,tdb,SYSTEM,lonlat
from pixels import project
from season_fifth import predict

cols=['x','y','z','vx','vy','vz']
offsets=np.array([[0.,0.]]+[[x,y] for x in [-11.,0.,11.] for y in [-11.,0.,11.] if x or y])


def build(work=base,coarse=20.):
    work.mkdir(exist_ok=True,parents=True)
    lib=work/('predict.so' if coarse==20 else f'predict-{coarse}.so')
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC',f'-DCOARSE_SEARCH={float(coarse)}','ztf_predict.cpp','-o',lib],check=True)
    f=ct.CDLL(str(lib.resolve())).extra
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_char_p,
                ct.c_double,ct.c_double,ct.c_double,ct.c_void_p]
    f.restype=ct.c_int
    return f


def check(d,a,q,center,station=site):
    if not len(q):return
    sel=q.iloc[np.linspace(0,len(q)-1,min(250,len(q)),dtype=int)]
    x=a.iloc[sel.trial]
    y=d.iloc[sel.member]
    t=y.mjd.to_numpy()
    pos=predict(x[cols].to_numpy(),(tdb(t)-x.epoch.to_numpy())[:,None],
                observer(t,station)[:,None,:])[0][:,0]
    delta=project(y[['ra','dec']].values,center)-project(np.column_stack(lonlat(pos)),center)
    err=norm(delta-sel[['dx','dy']].values)
    print('checked',len(sel),'matches, largest difference',err.max(),flush=True)
    assert err.max()<.0005


def match(fn,d,a,field,where,window=1800,station=site,seeds=None):
    center=field[:2]
    frame=basis(vec(*center))
    u,ix,n=np.unique(d.mjd.values,return_inverse=True,return_counts=True)
    t=tdb(u)
    xy=project(d[['ra','dec']].values,center)
    order=np.lexsort((xy[:,0],ix))
    p=np.ascontiguousarray(xy[order])
    e=np.ascontiguousarray(np.column_stack([observer(u,station)@frame.T,t,n.cumsum()-n,n.cumsum()]))
    st=a[cols].values
    ts=t[ix[a[keys].values]] if seeds is None else tdb(seeds.mjd.to_numpy()[a[keys].values])
    s=np.ascontiguousarray(np.column_stack([st[:,:3]@frame.T,st[:,3:]@frame.T,a.epoch.values,ts]))
    stats=np.zeros(3,dtype='i8')
    out=where/'extra.part'
    radius=np.tan(np.deg2rad(field[2]))*AS-20.
    code=fn(s.ctypes.data,len(s),e.ctypes.data,len(e),p.ctypes.data,str(out).encode(),
            SYSTEM,radius,float(window),stats.ctypes.data)
    if code:raise RuntimeError((code,stats))
    q=pd.read_csv(out)
    out.unlink()
    if len(q):
        q['member']=order[q.member]
        check(d,a,q,center,station)
        dist=norm(q[['dx','dy']].values[:,None,:]-offsets)
        q['control']=dist.argmin(axis=1)
        q['sep']=dist.min(axis=1)
        q['id']=d.id.to_numpy()[q.member]
    return q,stats


def run(i,fn,folder=base):
    now=time.monotonic()
    w=folder/f'{i:03d}'
    a=pd.read_csv(w/'a.csv.gz')
    d=pd.read_csv(w/'d.csv.gz')
    if not len(a):return
    q,stats=match(fn,d,a,fields()[i],w)
    q.to_csv(w/'extra.csv.gz',index=False)
    b=q[q.sep<2.5] if len(q) else q
    n=b.groupby('control').size().reindex(range(9),fill_value=0).tolist() if len(q) else [0]*9
    print('field',i,'trials',len(a),'exposure tests',stats.tolist(),'hits',n,
          'seconds',round(time.monotonic()-now,2),flush=True)
    (w/'extra.json').write_text(json.dumps(dict(trials=len(a),counts=stats.tolist(),hits=n)))
    return q


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tile',type=int,default=1)
    run(p.parse_args().tile,build())
