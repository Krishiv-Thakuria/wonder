"""Four distinct seasons with no requirement for a close pair in any year."""
from middle_pair import prepare,coordinates,ROOT,keys,subprocess,ct,pd,np,time,json,argparse
from north_fields import all_visits
from ztf_sparse import seasons,fitall
from ztf_extra import match,build as predict
from pan_search import inspect
from known import Catalog
from sky import AS,vec,norm
from scipy.spatial import cKDTree

base=ROOT/'four_years'
site='W84'

def build(where=base):
    where.mkdir(exist_ok=True,parents=True)
    exe=where/'years4.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','four_years.cpp','-o',exe],check=True)
    f=ct.CDLL(str(exe.resolve())).years4
    f.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*3
    f.restype=ct.c_int
    return f

def source(area,i,ex):
    folder=ROOT/area
    if area=='':
        from survey_download import fields
        region=dict(fields()).get(i)
        if region is None:return
    else:
        tab=pd.read_csv(folder/'fields.csv')
        if not (tab.tile==i).any():return
        r=tab[tab.tile==i].iloc[0]
        region=(r.ra,r.dec,r.radius)
    file=(ROOT/'fields'/f'{i:04d}.csv.gz') if area=='' else (folder/f'{i:03d}.csv.gz')
    if not file.exists():return
    d=pd.read_csv(file)
    q=prepare(d[d.ndet==1],ex,wide=True).dropna(subset=['V'])
    q=q.drop_duplicates('id').sort_values(['mjd','ra','id']).reset_index(drop=True)
    q['year']=seasons(q.mjd.values,region[0])
    return q,region
def select(q,cap):
    x=q[(q['flags']==0)&(q.bsemi>.65*q.asemi)&(q.fwhm/q.seeing).between(.64,1.50)&
        (q.err<.149)&(q.V<23.05)&(q.raerr<.26)&(q.decerr<.26)].copy()
    if not len(x):return x
    # Remove clear repeats on separate nights from seeding. Keep all for prediction.
    pairs=cKDTree(vec(x.ra,x.dec)).query_pairs(.95/AS,output_type='ndarray')
    days=x.mjd.values
    bad=np.unique(pairs[abs(days[pairs[:,0]]-days[pairs[:,1]])>.55])
    x=x.drop(index=x.index[bad]).copy()
    # Give each year some weight when a single campaign dominates.
    x['rank']=x.err+.035*abs(x.fwhm/x.seeing-1)+.10*(1.-x.bsemi/x.asemi)+.012*(x.V-20)
    x['number']=x.groupby('year')['rank'].rank(method='first')
    return x.nsmallest(cap,'number').sort_values(['mjd','ra','id']).reset_index(drop=True)
def scan(fn,d,center,file,lower):
    p=coordinates(d,center)
    yr=np.ascontiguousarray(d.year,dtype='i4')
    assert np.all(np.diff(yr)>=0) and np.all(np.diff(p[:,0])>=0)
    n=np.zeros(6,dtype='i8')
    code=fn(p.ctypes.data,yr.ctypes.data,len(p),str(file).encode(),n.ctypes.data,lower,1200.,2350.)
    try:
        if code:raise RuntimeError((code,n))
        z=pd.read_csv(file)
    finally:file.unlink(missing_ok=True)
    return n,z

def solve(f,lib,cat,d,q,center,work,lower):
    start=time.monotonic()
    counts,z=scan(f,d,center[:2],work/'temp.part',lower)
    print('quartets',work.name,counts.tolist(),round(time.monotonic()-start,2),flush=True)
    a=fitall(d,z,center[:2],station=site,minimum=lower-1) if len(z) else z
    s=dict(tile=work.name,initial=len(d),wide=len(q),counts=counts.tolist(),refined=len(a),hits=[0]*9,results=0,tests=0)
    if len(a):
        a['ids']=[' '.join(v) for v in d.id.to_numpy()[a[keys].values]]
        a.to_csv(work/'seeds.csv.gz',index=False)
        h,c=match(lib,q,a,center,work,window=2600.,station=site,seeds=d)
        s['tests']=int(c[1])
        if len(h):
            h=h[h.sep<1.3].copy()
            s['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(work/'hits.csv',index=False)
            if s['hits'][0]:
                r=inspect(a,q,h,cat,site=site)
                s['results']=len(r)
                if len(r):
                    r.to_csv(work/'orbits.csv',index=False)
                    q[q.id.isin(' '.join(r.ids).split())].to_csv(work/'positions.csv',index=False)
    s['time']=round(time.monotonic()-start,2)
    print('done',s,flush=True)
    return s

def run(area,first,last,cap,lower):
    tag=area or 'fields'
    folder=base/f'{tag}-{cap}-{lower:g}'
    f,lib=build(folder),predict(folder)
    ex=all_visits().sort_values('mjd').reset_index(drop=True)
    cat=Catalog()
    for i in range(first,last):
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        if sum(p.stat().st_size for p in folder.glob('???/*') if p.is_file())>110e6:return
        w=folder/f'{i:03d}'
        if (w/'stats.json').exists():continue
        data=source(area,i,ex)
        if data is None:continue
        q,center=data
        d=select(q,cap)
        if d.year.nunique()<4:continue
        print('start',tag,i,len(q),len(d),d.groupby('year').size().to_dict(),flush=True)
        w.mkdir(exist_ok=True)
        stats=solve(f,lib,cat,d,q,center,w,lower)
        (w/'stats.json').write_text(json.dumps(stats))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('area',choices=['fields','galactic','outer'])
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=4)
    p.add_argument('--cap',type=int,default=2200)
    p.add_argument('--lower',type=float,default=83.)
    a=p.parse_args()
    run('' if a.area=='fields' else a.area,a.start,a.stop,a.cap,a.lower)
