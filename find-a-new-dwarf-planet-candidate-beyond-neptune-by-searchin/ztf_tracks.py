"""Build blind sets of four ZTF nights and report shared positions."""
import argparse,ctypes as ct,time,subprocess,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import vec,AS,observer,basis,tdb,C
from pixels import project
from ztf_catalog import root,fetch,cone,path
from ztf_sample import get,objects

site='I41'
keys=['i','j','k','l']


def build(where):
    where.mkdir(exist_ok=True,parents=True)
    binary=where/'ztf.so'
    # Adapt only the output of the existing matcher. Keep the original
    # file unchanged since it fingerprints other searches on disk.
    src=Path('survey_quad.cpp').read_text()
    start=src.index('                                fprintf(out,"%d,%d,%d,%d,')
    end=src.index('\n',src.index('if(cnt[4]>2000000)',start))
    src=src[:start]+'                                votes.add(i,k,j,l,g,w,rms,speed/(vesc*sqrt(g)*g),T);'+src[end:]
    src=src.replace('struct Hit {','#include "ztf_votes.hpp"\nstruct Hit {')
    src=src.replace('fprintf(out,"i,j,k,l,g,w,rms,speed','Votes votes(n);fprintf(out,"member,group,support,i,j,k,l,g,w,rms,speed')
    src=src.replace('    fclose(out);','    votes.write(out);\n    fclose(out);')
    assert all(src.count(t)==1 for t in ['votes.add','votes.write','Votes votes(n)'])
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',binary],
                   check=True,input=src,text=True)
    fn=ct.CDLL(str(binary.resolve())).quad
    fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    fn.restype=ct.c_int
    return fn


def prepare(raw,simple):
    if simple:
        d=raw[(raw.diffpos==True)&(raw.ndet==1)].copy()
        d=d.rename(columns={'firstmjd':'mjd','meanra':'ra','meandec':'dec'})
        d['V']=20.
        d['id']=d.oid
    else:
        d=raw[(raw.sigmapsf<.25)&(raw.isdiffpos==1)&(raw.magpsf>15)&
              ((raw.rb>.48)|(raw.drb>.68))].copy().drop_duplicates('candid')
        d['V']=d.magpsf+d.fid.map({1:-.43,2:.32,3:.55})
        d['id']=d.candid.map(str)
    d=d.dropna(subset=['mjd','ra','dec','V']).sort_values(['mjd','ra','id']).reset_index(drop=True)
    assert d.id.is_unique
    if not len(d):return d
    # Suppress recurrent light at the same coordinates across nights.
    xyz=vec(d.ra,d.dec)
    ij=cKDTree(xyz).query_pairs(1.4/AS,output_type='ndarray')
    dt=abs(d.mjd.values[ij[:,0]]-d.mjd.values[ij[:,1]])
    remove=np.unique(ij[dt>1.])
    return d.drop(index=remove).reset_index(drop=True)


def coords(d,center,station=site):
    m,ix=np.unique(d.mjd.values,return_inverse=True)
    b=basis(vec(*center))
    o=observer(m,station)@b.T
    t=tdb(m)+o[:,2]/C
    o[:,:2]*=AS
    xy=project(d[['ra','dec']].values,center)
    return np.column_stack([t[ix],xy,o[ix],d.V])


def match(fn,d,center,span,where,station=site):
    q=coords(d,center,station)
    order=np.lexsort((q[:,1],q[:,0]))
    p=np.ascontiguousarray(q[order],dtype='f8')
    a=d.iloc[order].reset_index(drop=True)
    out=where/'quad.part'
    n=np.zeros(5,dtype='i8')
    status=fn(p.ctypes.data,len(p),str(out).encode(),n.ctypes.data,span)
    if status:
        out.unlink(missing_ok=True)
        raise RuntimeError((status,n))
    q=pd.read_csv(out)
    out.unlink()
    assert q.support.sum()==4*n[-1]
    return a,q,n


def groups(q,d):
    if not len(q):return pd.DataFrame(columns=["group","sets","positions","nights"])
    rec=[]
    for label,g in q.groupby('group'):
        ids=g.member.to_numpy()
        m=d.iloc[ids]
        rec.append(dict(group=label,sets=int(g.support.sum())//4,positions=len(ids),nights=m.mjd.astype(int).nunique(),
                     span=np.ptp(m.mjd),first=m.mjd.min(),last=m.mjd.max(),
                     V=m.V.median(),r=np.median(1./g.g),rms=g.rms.min()))
    return pd.DataFrame(rec).sort_values(['nights','sets'],ascending=False)


def run(ra,dec,radius,span,simple,fn=None):
    start=time.monotonic()
    sql=(objects if simple else cone)(ra,dec,radius)
    raw=(get if simple else fetch)(sql)
    where=root/(path(sql).name[:16]+'-'+str(span))
    where.mkdir(exist_ok=True,parents=True)
    if fn is None:fn=build(where)
    d=prepare(raw,simple)
    print(where.name,'rows',len(raw),'seeds',len(d),'visits',d.mjd.nunique(),flush=True)
    if not len(d):return
    a,q,n=match(fn,d,(ra,dec),span,where)
    g=groups(q,a)
    print('matched',n.tolist(),'groups',len(g),'seconds',round(time.monotonic()-start,1),flush=True)
    if len(g):print(g.head(8).round(3).to_string(index=False),flush=True)
    a.to_csv(where/'sources.csv.gz',index=False)
    g.to_csv(where/'groups.csv',index=False)
    q.to_csv(where/'quad.csv.gz',index=False,compression={'method':'gzip','compresslevel':2})
    summary=dict(raw=len(raw),kept=len(d),ra=ra,dec=dec,radius=radius,counts=n.tolist(),
                 groups=len(g),simple=simple,span=span)
    (where/'run.json').write_text(json.dumps(summary))
    return where


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ra',type=float,nargs='?',default=26.4)
    p.add_argument('dec',type=float,nargs='?',default=-1.25)
    p.add_argument('radius',type=float,nargs='?',default=1.5)
    p.add_argument('--span',type=int,default=55)
    p.add_argument('--simple',action='store_true')
    run(**vars(p.parse_args()))
