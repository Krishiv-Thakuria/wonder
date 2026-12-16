"""Resolve the VR group positions into observations and profile connected tracks."""
from decam_vrlink import *
from decam_colorid import measure
from decam_colortest import timed
from decam_colorcheck import screen
from canfind_profile import profile
from known import Catalog
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
def components(a):
    ids=a.ids.str.split(expand=True).to_numpy().ravel()
    v,ix=np.unique(ids,return_inverse=True)
    ij=ix.reshape(-1,3)
    i,j=ij[:,:2].ravel(),ij[:,1:].ravel()
    n,k=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(len(v),len(v))),directed=False)
    return [sorted(v[k==i]) for i in range(n)]
def check(p,ex,c):
    a=pd.read_csv(p/'triples.csv')
    groups=components(a)
    d=read(p)
    names=pd.unique(a.ids.str.split(expand=True).to_numpy().ravel())
    targets=d.set_index('id').loc[names].reset_index()
    print('tile',p.name,'tracks',len(groups),'targets',len(targets),flush=True)
    parts=[];fresh=False
    for j in range(0,min(320,len(targets)),80):
        h=p/str(j)
        h.mkdir(exist_ok=True)
        if stop():return
        if not (h/'measure.csv.gz').exists():
            if fresh:time.sleep(111)
            if stop():return
            fresh=True
        b=measure(targets.iloc[j:j+80],h)
        if b is None:return
        parts.append(b)
    z=pd.concat(parts).drop_duplicates('measid')
    x=timed(z[z.exposure.isin(ex.exposure)],ex)
    x.to_csv(p/'points.csv.gz',index=False)
    r=screen(x,set(x.objectid),c)
    r.to_csv(p/'names.csv',index=False)
    q=r[r.worst<1.5].set_index('id')
    results=[];seen=set()
    for ids in groups+list(a.ids.str.split()):
        if stop():return
        key=' '.join(sorted(ids))
        if key in seen:continue
        seen.add(key)
        y=x[x.objectid.isin(ids)]
        if not y.expnum.is_unique or len(y)<6 or y.objectid.nunique()!=len(ids):continue
        if y.objectid.nunique()>8:continue
        names=sorted(set(q.loc[q.index.isin(ids)].name))
        s=profile(y,nr=522,nv=25)
        if not len(s):continue
        b=s.iloc[0]
        v=s[s.delta<9.]
        known=sum(i in q.index for i in ids)
        results.append(dict(ids=key,n=len(y),days=np.ptp(y.mjd.to_numpy()),V=y.V.median(),rms=b.rms,
            H=b.H,Hmin=v.H.min(),Hmax=v.H.max(),r=b.r,chi=b.chi,known=known,names=' | '.join(names)))
    if results:
        t=pd.DataFrame(results).sort_values(['known','rms'])
        t.to_csv(p/'solutions.csv',index=False)
        print(t[['n','days','V','rms','Hmin','Hmax','known','names']].round(3).head(8).to_string(index=False),flush=True)
    (p/'checked').touch()
    return fresh
def run(minutes=162):
    ex=all_visits();c=Catalog()
    end=time.monotonic()+minutes*60
    while time.monotonic()<end and not stop():
        for p in sorted(root.glob('*/triples.csv')):
            if stop():return
            if (p.parent/'checked').exists():continue
            fresh=check(p.parent,ex,c)
            if fresh is None:return
            if fresh:time.sleep(104)
        time.sleep(51)
if __name__=='__main__':run()
