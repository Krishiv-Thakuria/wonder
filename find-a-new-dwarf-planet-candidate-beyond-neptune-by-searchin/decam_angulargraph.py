"""Assemble and profile connected groups from within-season pair tests."""
from decam_angularsolve import *
from sky import AS,norm,vec
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from decam_angularids import screen
def groups(d):
    a=d[d.known.notna()].copy()
    v=pd.unique(a[['first','second']].to_numpy().ravel())
    n=pd.Series(np.arange(len(v)),index=v)
    adj=coo_matrix((np.ones(len(a)),(n.loc[a['first']],n.loc[a.second])),shape=(len(v),len(v)))
    k,labels=connected_components(adj,directed=False)
    return [sorted(v[labels==i]) for i in range(k)]
def points(w,ex):
    d=pd.concat([pd.read_csv(f) for f in [w/'measure.csv.gz',w/'pairs'/'measure.csv.gz'] if f.exists()]).drop_duplicates('measid')
    return timed(d[d.exposure.isin(ex.exposure)],ex)
def summarize(w,ex,c):
    d=pd.read_csv(w/'checks.csv')
    g=groups(d)
    m=points(w,ex)
    ids=set(sum(g,[]))
    if not len(ids):return
    q=screen(m,ids,c)
    q.to_csv(w/'identified.csv',index=False)
    bodies=q[q.worst<1.5].set_index('id').name.to_dict()
    rows=[]
    for k,keys in enumerate(g):
        y=m[m.objectid.isin(keys)].sort_values('mjd')
        if not y.expnum.is_unique:continue
        sol=profile(y,nr=346,nv=21)
        if not len(sol):continue
        b=sol.iloc[0]
        t=sol[sol.delta<9]
        h=q[q.id.isin(keys)].sort_values('rough').iloc[0]
        r=dict(k=k,n=len(y),nights=(y.mjd-.6).astype(int).nunique(),days=np.ptp(y.mjd.to_numpy()),date=y.mjd.mean(),V=y.V.median(),dV=np.ptp(y.V.to_numpy()),
               rms=b.rms,chi=b.chi,r=b.r,H=b.H,lo=t.r.min(),hi=t.r.max(),hmin=t.H.min(),hmax=t.H.max(),approx=h['name'],near=h.rough,
               matched=sum(i in bodies for i in keys),groups=len(keys),names='|'.join(sorted(set(bodies.get(i,'') for i in keys))),ids=' '.join(keys))
        rows.append(r)
    if not rows:return
    a=pd.DataFrame(rows)
    a.to_csv(w/'groups.csv',index=False)
    print(w.name,'sets',len(a),'known',sum(a.matched==a.groups),flush=True)
    print(a[a.matched<a.groups].drop(columns=['ids','names','groups','matched','lo','hi','dV']).round(3).to_string(index=False),flush=True)
    return a
def live():
    ex=all_visits()
    c=Catalog()
    for f in sorted(work.glob('1???/checks.csv')):
        w=f.parent
        if (w/'groups.csv').exists():continue
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        summarize(w,ex,c)
if __name__=='__main__':live()
