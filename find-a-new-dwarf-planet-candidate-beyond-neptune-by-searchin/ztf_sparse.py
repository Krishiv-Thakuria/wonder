"""Search sparse three-season ZTF arcs with a short pair at either edge."""
import argparse,ctypes as ct,json,time,subprocess
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from ztf_sweep import fields,root,get,objects
from ztf_tracks import site,keys,coords
from season_fifth import initial,refine,predict
from sky import vec,norm,observer,tdb,AS

base=root/'edge'


def build(where=base):
    where.mkdir(exist_ok=True,parents=True)
    exe=where/'edge.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','ztf_sparse.cpp','-o',exe],check=True)
    f=ct.CDLL(str(exe.resolve())).edge_pair
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*3
    f.restype=ct.c_int
    return f


def prepare(raw):
    # Null diffpos is undetermined, not negative. Verify the sign
    # against ztf.detection if an association survives the screen.
    d=raw[(raw.diffpos!=False)&(raw.ndet==1)].copy()
    d=d.rename(columns={'firstmjd':'mjd','meanra':'ra','meandec':'dec','oid':'id'})
    d=d.dropna(subset=['mjd','ra','dec']).sort_values(['mjd','ra','id']).reset_index(drop=True)
    d['V']=20. # the edge matcher does not read this column
    ij=cKDTree(vec(d.ra,d.dec)).query_pairs(.9/AS,output_type='ndarray')
    rm=np.unique(ij[abs(d.mjd.values[ij[:,0]]-d.mjd.values[ij[:,1]])>1.])
    return d.drop(index=rm).reset_index(drop=True)


def seasons(t,ra):
    return np.rint((t-51544.5)/365.25-((ra-100.)%360.)/360.).astype(int)


def trial(f,d,center,out,gap=9.,span=1200.,minimum=1.4,projection=coords):
    p=projection(d,center)
    assert np.all(np.diff(p[:,0])>=0)
    p=np.ascontiguousarray(p,dtype='f8')
    n=np.zeros(6,dtype='i8')
    code=f(p.ctypes.data,len(p),str(out).encode(),n.ctypes.data,gap,span,minimum)
    if code:
        out.unlink(missing_ok=True)
        raise RuntimeError(('edge limit',n.tolist()))
    q=pd.read_csv(out)
    out.unlink()
    if len(q):
        t=d.mjd.values[q[keys].values]
        year=seasons(t,center[0])
        valid=(year[:,3]-year[:,0]>=2)&(np.sum(np.diff(year,axis=1)>0,axis=1)==2)
        q=q[valid].reset_index(drop=True)
    return q,n


def fitall(d,q,center,station=site,minimum=53.):
    p=vec(d.ra,d.dec)
    v,ix=np.unique(d.mjd.values,return_inverse=True)
    o=observer(v,station)[ix]
    t=tdb(v)[ix]
    results=[]
    for j in range(0,len(q),2500):
        w=q.iloc[j:j+2500].copy()
        idx=w[keys].to_numpy()
        guess,epoch=initial(w,idx,center,p,o,t)
        b,r=refine(guess,t[idx]-epoch[:,None],o[idx],p[idx])
        keep=(r<.34)&(norm(b[:,:3])>minimum)
        a=w[keep].copy()
        a['rms2']=r[keep]
        a['epoch']=epoch[keep]
        a['r']=norm(b[keep,:3])
        a[['x','y','z','vx','vy','vz']]=b[keep]
        results.append(a)
    if not results:return q.copy()
    return pd.concat(results,ignore_index=True)


def run(i,f,gap=9.,span=1200.,sub=base):
    t=time.monotonic()
    ra,dec,r=fields()[i]
    src=get(objects(ra,dec,r))
    d=prepare(src)
    work=sub/f'{i:03d}'
    work.mkdir(exist_ok=True,parents=True)
    print('field',i,'rows',len(d),'undetermined',d.diffpos.isna().sum(),flush=True)
    q,n=trial(f,d,(ra,dec),work/'trial.part',gap,span)
    print('trials',n.tolist(),'three seasons',len(q),'seconds',round(time.monotonic()-t,2),flush=True)
    a=fitall(d,q,(ra,dec))
    if len(a):
        a['ids']=[' '.join(x) for x in d.id.to_numpy()[a[keys].values]]
        a=a.sort_values('rms2')
        print(a[['ids','rms2','r']].head(3).round(4).to_string(index=False),flush=True)
    d[['id','ra','dec','mjd','diffpos']].to_csv(work/'d.csv.gz',index=False)
    a.to_csv(work/'a.csv.gz',index=False)
    s=dict(tile=i,raw=len(src),size=len(d),gap=gap,span=span,counts=n.tolist(),seasons=len(q),keep=len(a))
    (work/'run.json').write_text(json.dumps(s))
    print('refined',len(a),'seconds',round(time.monotonic()-t,2),flush=True)
    return d,q,a


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tile',type=int,default=1)
    p.add_argument('--gap',type=float,default=9.)
    p.add_argument('--span',type=float,default=1200.)
    a=p.parse_args()
    run(a.tile,build(),a.gap,a.span)
