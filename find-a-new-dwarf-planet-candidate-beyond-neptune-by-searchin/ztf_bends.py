"""Search across field boundaries for ZTF short-season curvature."""
from ztf_oppositions import *
from ztf_pluto import separation
from sky import AS,vec,norm,unit
from scipy.spatial import cKDTree
home=ROOT/'bends'
def pool(stop):
    groups=[]
    prior={}
    info=[]
    for i,loc in enumerate(grid()[:stop]):
        p=dest/f'{i:03d}'/'stats.json'
        if not p.exists() or not path(query(*loc)).exists():continue
        d=data(i)
        d['tile']=i
        for r in json.loads((p.parent/'tests.json').read_text()):
            if r.get('catmax',999)>1.5:continue
            for key in r['ids'].split():prior[key]=r['nearest']
        info.append(dict(i=i,n=len(d),**dict(zip(['ra','dec','radius'],loc))))
        groups.append(d)
    a=pd.concat(groups,ignore_index=True).drop_duplicates('id').sort_values(['mjd','id']).reset_index(drop=True)
    a['prior']=a.id.map(prior)
    a['index0']=a.index
    print('fields',len(info),'positions',len(a),'previous',len(prior),flush=True)
    return a,pd.DataFrame(info)
def build():
    home.mkdir(exist_ok=True,parents=True)
    so=home/'bends.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','ztf_bends.cpp','-o',so],check=True)
    f=ct.CDLL(str(so.resolve())).bend
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f
def search(fn,d,center,span,filename):
    a=np.ascontiguousarray(coords(d,center),dtype='f8')
    assert np.all(np.diff(a[:,0])>=0)
    n=np.zeros(4,dtype='i8')
    code=fn(a.ctypes.data,len(a),str(filename).encode(),n.ctypes.data,span)
    if code:raise ValueError(code,n.tolist())
    q=pd.read_csv(filename)
    filename.unlink()
    return q,n
def run(stop,span):
    fn=build()
    d,info=pool(stop)
    home.mkdir(exist_ok=True)
    d.to_csv(home/'groups.csv.gz',index=False)
    info.to_csv(home/'fields.csv',index=False)
    return scan(fn,d,info,span,home)
def scan(fn,d,info,span,where):
    v=vec(d.ra,d.dec)
    tree=cKDTree(v)
    rows=[]
    tests=[]
    for x in info.itertuples():
        if (ROOT/'halt').exists() or (home/'stop').exists():return
        ix=np.array(sorted(tree.query_ball_point(vec(x.ra,x.dec),9.8*3600/AS)),dtype=int)
        u=d.iloc[ix].reset_index(drop=True)
        # Drop bodies in previously confirmed four-night groups, while
        # retaining other visits, even those with only two detections.
        b=u[u.prior.isna()].reset_index(drop=True)
        if len(b)<3:continue
        z,n=search(fn,b,(x.ra,x.dec),span,where/'scan.part')
        a=b.index0.to_numpy()
        for k in ['i','j','k']:z[k]=a[z[k].to_numpy(int)]
        z=z[d.tile.values[z.i.to_numpy(int)]==x.i].copy()
        z['tile']=x.i
        rows.append(z)
        tests.append(dict(field=x.i,n=len(b),pairs=n[0],bound=n[1],triples=n[2],curved=n[3],kept=len(z)))
        if len(z)>25 or x.i%20==0:print('scan',x.i,len(b),n.tolist(),len(z),flush=True)
    h=pd.concat(rows,ignore_index=True)
    for k in ['i','j','k']:h[k]=h[k].astype(int)
    h.to_csv(where/'triples.csv.gz',index=False)
    counts=pd.DataFrame(tests)
    counts.to_csv(where/'tests.csv',index=False)
    print('total',counts.sum().to_dict(),'distinct',len(h),'dates',len(np.unique(h[['i','j','k']].values)),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=205)
    p.add_argument('--span',type=float,default=162.)
    a=p.parse_args()
    run(a.stop,a.span)
