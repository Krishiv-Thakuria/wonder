"""Discover candidate motion from single stacks using only local VISTA catalogs."""
from vista_measure import *
from astropy.table import Table
from ztf_tracks import coords
from rubin_dec_link import build,keys
from arc_nodes import limited
from sky import elements
import ctypes as ct
def sources(r):
    cache=home/f'stars-{r.row}.csv.gz'
    if cache.exists():return pd.read_csv(cache)
    data=fetch(r)
    with fits.open(io.BytesIO(data)) as f:
        assert f[0].header['FILTER']==r.filter and 0.<r.minutes<19.
        d=pd.concat([read_chip(f,j) for j in range(1,len(f))],ignore_index=True)
        d['row']=r.row
        d['mjd']=.5*(f[0].header['MJD-OBS']+f[0].header['MJD-END'])
        d['filter']=r.filter
        d['id']=['V%d_%02d_%d'%(r.row,c,n) for c,n in zip(d.chip,d.n)]
        assert d.id.is_unique
        d.to_csv(cache,index=False)
    return d
def available():
    a=pd.read_csv(home/'checks.csv')
    return a[a.dp_id.map(lambda s:(home/'sources'/(s.replace(':','_')+'.fits.gz')).is_file())].drop_duplicates('row').copy()
def data(q):
    rows=[]
    for r in q.itertuples():
        if (ROOT/'halt').exists() or (home/'stop').exists():raise RuntimeError('paused')
        rows.append(sources(r))
    a=pd.concat(rows,ignore_index=True).sort_values(['mjd','id']).reset_index(drop=True)
    return a
def select(a):
    v=vec(a.ra,a.dec)
    i,j=cKDTree(v).query_pairs(.92/AS,output_type='ndarray').T
    diff=abs(a.mjd.values[i]-a.mjd.values[j])>.5
    static=np.zeros(len(a),bool)
    static[i[diff]]=True
    static[j[diff]]=True
    ok=(~static)&(a.sn>5.15)&(a.conf>65.)&(a.flag<1.)&(a['class'].isin([-1,-2,1]))&(a['shape']<.52)&a.x.between(14,2034)&a.y.between(14,2034)
    b=a[ok].copy()
    b['V']=b.instrumental
    print('full',len(a),'static',sum(static),'use',len(b),'nights',b.mjd.astype(int).nunique(),flush=True)
    print(b.groupby('row').agg(n=('id','size'),t=('mjd','first'),band=('filter','first'),sn=('sn','median'),med=('V','median')).sort_values('t').round(2).to_string(),flush=True)
    return b
def matches(b,center,span,root):
    root.mkdir(parents=True,exist_ok=True)
    fn=build(False,root)
    p=coords(b,center,station=site)
    ind=np.lexsort((p[:,1],p[:,0]))
    d=b.iloc[ind].reset_index(drop=True)
    p=np.ascontiguousarray(p[ind],dtype='f8')
    v=np.zeros(5,dtype='i8')
    tmp=root/'matches.tmp'
    code=fn(p.ctypes.data,len(b),str(tmp).encode(),v.ctypes.data,float(span))
    if code:
        tmp.unlink(missing_ok=True)
        raise RuntimeError((code,v))
    h=pd.read_csv(tmp)
    tmp.unlink()
    print('counts',v.tolist(),'quartets',len(h),flush=True)
    return d,h,v
def run(key,limit=0):
    a=available()
    a=a[a.target.str.startswith('201') if key=='XMM' else a.target.str.startswith('031')]
    if limit:a=a.groupby('target',sort=False).head(limit)
    print('fields',key,len(a),flush=True)
    if not len(a):return
    allrows=data(a)
    b=select(allrows)
    w=home/(key+'-'+str(len(a)))
    center=(35.55,-4.8) if key=='XMM' else (53.,-27.9)
    if len(b)>56000 or len(b)<4:return
    d,h,v=matches(b,center,88.,w)
    if not len(h):return
    h.to_csv(w/'quad.csv',index=False)
    d.iloc[np.unique(h[keys].values)].to_csv(w/'measurements.csv',index_label='idx')
    print(h.nsmallest(4,'rms').round(6).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('key',choices=['XMM','CDFS'])
    p.add_argument('--limit',type=int,default=0)
    a=p.parse_args()
    run(a.key,a.limit)
