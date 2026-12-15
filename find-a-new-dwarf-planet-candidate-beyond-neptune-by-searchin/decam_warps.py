"""Enumerate Pan-STARRS1 visits near the June 2013 DECam motion."""
from decam_may import *
from ps1 import base
import gzip
where=target/'warps'
def lookup(label,xy):
    where.mkdir(exist_ok=True,parents=True)
    p=where/(label+'.txt.gz')
    if not p.exists():
        src=''.join('%.7f %.7f\n'%(x,y) for x,y in xy)
        print(label,'points',len(xy),flush=True)
        u=requests.post(base+'ps1filenames.py',data={'type':'warp','filters':'grizy'},
             files={'file':('positions.txt',src)},timeout=(25,200))
        u.raise_for_status()
        if not u.content.startswith(b'projcell') or len(u.content)>45000000:raise ValueError(u.content[:150])
        p.write_bytes(gzip.compress(u.content,mtime=0))
    return pd.read_csv(p,sep=r'\s+')
def tracks(st,e,t):
    return predict(st,tdb(t)-e,observer(t,'F51'))[0]
def plan():
    d=verify()
    st,e,_=cloud(d,.5,9)
    t=np.arange(56325.,56589.,3.)
    r=norm(st[:,:3])
    z=tracks(st[[r.argmin(),np.argmin(abs(r-46)),r.argmax()]],e,t)
    xy=np.column_stack(lonlat(z.reshape(-1,3)))
    u=lookup('range',xy)
    u=u[(u.mjd>min(t))&(u.mjd<max(t))&(u.badflag==0)].copy()
    print('visits',u.mjd.nunique(),'files',u.filename.nunique(),flush=True)
    t,j=np.unique(u.mjd,return_inverse=True)
    if not len(t):return
    z=tracks(st,e,t)
    mn=np.empty(len(u))
    for k,day in enumerate(t):
        ix=np.flatnonzero(j==k)
        mn[ix]=AS*cKDTree(z[:,k]).query(vec(u.ra.to_numpy()[ix],u.dec.to_numpy()[ix]))[0]
    u['miss']=mn
    b=u.sort_values('miss').drop_duplicates('filename')
    a=b[b.miss<.56*3600].copy()
    print('survey',len(a),'times',a.mjd.nunique(),flush=True)
    if not len(a):return
    t=np.unique(a.mjd)
    z=tracks(st,e,t)
    ids=np.argsort(r)[np.linspace(0,len(r)-1,11).astype(int)]
    xy=np.column_stack(lonlat(z[ids].reshape(-1,3)))
    if not (where/'exact.txt.gz').exists():time.sleep(16)
    b=lookup('exact',xy)
    b=b[(b.badflag==0)&b.mjd.isin(t)].copy()
    p=vec(b.ra,b.dec)
    b['miss']=AS*np.array([np.min(norm(z[:,k]-v)) for k,v in zip(np.searchsorted(t,b.mjd),p)])
    x=b[b.miss<.02].drop_duplicates('filename').sort_values('mjd')
    print('on path',len(x),x.mjd.nunique(),flush=True)
    print(x[['mjd','filter','shortname','ra','dec','miss']].head(30).round(5).to_string(index=False),flush=True)
    x.to_csv(where/'visits.csv',index=False)
if __name__=='__main__':plan()
