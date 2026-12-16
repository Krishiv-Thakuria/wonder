"""Allow the four discovery dates to come from two hemispheres and surveys."""
import ctypes as ct,subprocess,json,time
from functools import lru_cache
from pathlib import Path
import numpy as np,pandas as pd
from sky_drift import fields,file,get,filtered,root,site,prepare,stop
from ztf_nightly import positions,grid,query,path,get as zget
from ztf_tracks import coords,keys
from ztf_sparse import seasons,initial,refine
from sky import vec,norm,unit,basis,AS,observer,tdb,elements
from orbit import Fit
from known import Catalog
from proximity import state
from canfind_profile import statecols
base=root/'joint'
def build(dest):
    dest.mkdir(exist_ok=True,parents=True)
    src=Path('survey_seasons.cpp').read_text()
    for a,b,n in [('1./49.','1./27.',1),('1./54.','1./30.',1),
                  ('1./50.','1./28.',2),('dt*87+1','dt*170+1',1),
                  ('if(dt<2.','if(dt<.45',1),
                  ('double gg=g,w,err,v;', 'if(a.m==b.m&&a.m==c.m&&a.m==last.m)continue;double gg=g,w,err,v;',1)]:
        assert src.count(a)==n
        src=src.replace(a,b)
    lib=dest/'mixed.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',lib],
                  check=True,input=src,text=True)
    f=ct.CDLL(str(lib.resolve())).seasons
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f

@lru_cache(maxsize=22)
def alerts(k):
    q=query(*grid()[k])
    assert path(q).exists()
    return positions(zget(q)).assign(code='I41')
def table(r,extra=2.8):
    center=vec(r.ra,r.dec)
    limit=r.radius+extra
    v=[]
    for k,(ra,dec,radius) in enumerate(grid()):
        if AS*norm(vec(ra,dec)-center)>3600*(radius+limit+.1):continue
        if not path(query(ra,dec,radius)).exists():continue
        d=alerts(k)
        v.append(d[AS*norm(vec(d.ra,d.dec)-center)<3600*limit])
    if not v:return
    q=filtered(r)
    if not file(q).exists():return
    a=prepare(get(q))
    a=a[(a.V<21.95)&(a.V>15.5)&(a.mean_fwhm<4.)&(a.nimaflags<8)].copy()
    b=pd.concat(v).drop_duplicates('id')
    fields=['id','mjd','ra','dec','V','code']
    d=pd.concat([a.assign(code=site)[fields],b[fields]],ignore_index=True)
    if d.code.nunique()<2:return
    return d.sort_values(['mjd','ra','id']).reset_index(drop=True)
def geometry(d,c):
    p=np.zeros((len(d),7))
    o=np.zeros((len(d),3))
    for k,(code,a) in enumerate(d.groupby('code')):
        p[a.index]=coords(a,c,station=code)
        p[a.index,6]=k
        m,ix=np.unique(a.mjd.to_numpy(),return_inverse=True)
        o[a.index]=observer(m,code)[ix]
    return p,o
def trial(d,c,w,fn,edge=False):
    p,o=geometry(d,c)
    order=np.lexsort((p[:,1],p[:,0]))
    p=np.ascontiguousarray(p[order],dtype='f8')
    n=np.zeros(8 if edge=='middle' else 6,dtype='i8')
    f=w/'quad.part'
    try:
        if edge=='four':
            year=seasons(d.mjd.to_numpy()[order],c[0]).astype('i4')
            code=fn(p.ctypes.data,year.ctypes.data,len(d),str(f).encode(),n.ctypes.data,31.,800.,3287.)
        else:
            code=fn(p.ctypes.data,len(d),str(f).encode(),n.ctypes.data,2900. if edge else 2360.)
        if code:raise RuntimeError(f'quad status {code}')
        q=pd.read_csv(f)
    finally:f.unlink(missing_ok=True)
    for k in keys:q[k]=order[q[k].to_numpy(dtype=int)]
    if not len(q):return n,q
    idx=q[keys].to_numpy()
    year=seasons(d.mjd.to_numpy()[idx],c[0])
    assert np.all(np.ptp(p[np.argsort(order),6][idx],axis=1)==1.)
    m=d.V.where(d.code==site).to_numpy()[idx]
    if edge=='four':
        use=(np.diff(year,axis=1)>0).all(axis=1)
    elif edge=='middle':
        dy=np.diff(year,axis=1)
        use=(dy[:,0]>0)&(dy[:,1]==0)&(dy[:,2]>0)
    elif edge:
        dy=np.diff(year,axis=1)
        use=(dy[:,1]>0)&(((dy[:,0]==0)&(dy[:,2]>0))|((dy[:,0]>0)&(dy[:,2]==0)))
    else:
        use=(year[:,0]==year[:,1])&(year[:,2]==year[:,3])&(year[:,0]<year[:,2])
    q=q[use&(np.nanmax(m,axis=1)-np.nanmin(m,axis=1)<1.35)].reset_index(drop=True)
    v=vec(d.ra,d.dec)
    t=tdb(d.mjd.to_numpy())
    blocks=[]
    for j in range(0,len(q),1450):
        a=q.iloc[j:j+1450].copy()
        ids=a[keys].to_numpy()
        s,epoch=initial(a,ids,c,v,o,t)
        h,r=refine(s,t[ids]-epoch[:,None],o[ids],v[ids])
        a[statecols]=h
        a['rms']=r
        a['epoch']=epoch
        a['r']=norm(h[:,:3])
        a['H']=np.nanmedian(d.V.where(d.code==site).to_numpy()[ids],axis=1)-10*np.log10(a.r)
        a['south']=(d.code.to_numpy()[ids]==site).sum(axis=1)
        a=a[(a.rms<.39)&(a.r>29.)]
        if len(a):blocks.append(a)
    return n,pd.concat(blocks,ignore_index=True) if blocks else q.iloc[:0]
def search(start=0,end=180,fn=None,folder=base,edge=False):
    if fn is None:fn=build(folder)
    for r in fields().iloc[start:end].itertuples():
        if stop() or (base/'stop').exists() or sum(f.stat().st_size for f in folder.rglob('*.gz'))>130e6:return
        w=folder/str(r.tile)
        if (w/'stats.json').exists() or not file(filtered(r)).exists():continue
        d=table(r)
        if d is None:continue
        ns=(d.code==site).sum()
        if len(d)>50000:print('large',r.tile,len(d));continue
        start_time=time.monotonic()
        print('begin',r.tile,len(d),ns,flush=True)
        w.mkdir(exist_ok=True)
        n,x=trial(d,(r.ra,r.dec),w,fn,edge=edge)
        bright=0
        if len(x):
            bright=int(sum(x.H<6.3))
            d.iloc[np.unique(x[keys].to_numpy())].to_csv(w/'seeds.csv.gz',index_label='idx')
            x.to_csv(w/'states.csv.gz',index=False)
        print('result',r.tile,n.tolist(),len(x),bright,round(time.monotonic()-start_time,2),flush=True)
        (w/'stats.json').write_text(json.dumps(dict(n=len(d),south=int(ns),counts=n.tolist(),refine=len(x),bright=bright)))
if __name__=='__main__':search()
