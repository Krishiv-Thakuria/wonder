"""Compress rapid Rubin bursts without relying on reported object associations."""
from rubin_singlechain import *
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
out=home/'bursts'

def sample(a):
    a=a.reset_index(drop=True)
    t=a.mjd.to_numpy();u=vec(a.ra,a.dec)
    # Connected detections in the same six-minute interval. Reject confused groups
    # and require internal scatter compatible with a slow source at these times.
    i,j=cKDTree(u).query_pairs(.62/AS,output_type='ndarray').T
    chunk=np.floor(t*240).astype(np.int64)
    ok=chunk[i]==chunk[j]
    i=i[ok];j=j[ok]
    mat=coo_matrix((np.ones(len(i)),(i,j)),shape=(len(t),len(t)))
    n,group=connected_components(mat,directed=False)
    w=1./np.hypot(a.sig.to_numpy(),.065)**2
    def total(x):return np.bincount(group,weights=x)
    wt=total(w)
    def avg(x):return total(w*x)/wt
    m=avg(t)
    p=unit(np.stack([avg(x) for x in u.T],axis=1))
    ra,dec=lonlat(p)
    err=AS*norm(p[group]-u)
    rms=np.sqrt(avg(err**2))
    members=np.bincount(group)
    sig=np.maximum(.07,1./np.sqrt(wt))
    span=a.assign(bin=group).groupby('bin').mjd.agg(['min','max'])
    hours=(span['max']-span['min']).to_numpy()*24.
    z=pd.DataFrame(dict(group=np.arange(n),mjd=m,ra=ra,dec=dec,sig=sig,night=(m-.6).astype(int),
        V=avg(a.V.to_numpy()),rms=rms,span=hours,n=members,sn=avg(a.sn.to_numpy()),rel=avg(a.reliability.fillna(.5).to_numpy())))
    z['spread']=np.sqrt(avg((a.V.to_numpy()-z.V.to_numpy()[group])**2))
    return z,a.assign(group=group)

def build():
    out.mkdir(exist_ok=True)
    d=pd.read_csv(home/'positive.csv.gz')
    for b,lo,hi in [('cosmos',144,155),('equinox',185,190)]:
        if stop():break
        q=out/b
        q.mkdir(exist_ok=True)
        a=d[d.ra.between(lo,hi)].sort_values('mjd')
        z,m=sample(a)
        z['tight']=(z.rms<np.hypot(.16,1.35*z.span))&(z.spread<.36)&(z.rel>.47)
        print(b,len(a),len(z),z.tight.sum(),sum(z.tight&(z.n>=2)),sum(z.tight&(z.n>=3)),flush=True)
        m.to_csv(q/'members.csv.gz',index=False)
        z.to_csv(q/'bins.csv.gz',index=False)
        x=z[z.tight]
        print(x.groupby((x.night//50)*50).agg(n=('mjd','size'),dates=('night','nunique'),multi=('n',lambda v:sum(v>=2)),bright=('V',lambda v:sum(v<22.8))),flush=True)
def search():
    import rubin_singlearc as arc
    for name in ['equinox','cosmos']:
        if stop():return
        q=out/name
        x=pd.read_csv(q/'bins.csv.gz')
        y=x[x.tight&((x.n>=2)|(x.night>61100))].sort_values('mjd').reset_index(drop=True)
        arc.home=q
        y.to_csv(q/'input.csv.gz',index=False)
        print(name,len(y),y.night.nunique(),flush=True)
        arc.scan(y)

if __name__=='__main__':
    build()
    if '--search' in sys.argv:search()
