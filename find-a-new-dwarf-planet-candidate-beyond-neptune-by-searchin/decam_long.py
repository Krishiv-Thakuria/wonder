"""Project distance and radial-speed uncertainty to other seasons of DECam."""
from decam_profile import *
from scipy.spatial import cKDTree
from ztf_extra import offsets
home=place/'other'
def cases():
    m,b,c,d,a,p=load_all()
    for k in [327,321,278,259,336]:
        h=a[(a.seed==k)&(a.nights==3)]
        if k==336:h=h.iloc[:1]
        q=p[(p.seed==k)&p.id.isin(set(h['first'])|set(h.second))]
        y=pd.concat([b.loc[m.loc[k].ids.split()],q],ignore_index=True).sort_values('mjd').reset_index(drop=True)
        yield k,y
def family(y,cap=1400):
    c=arc(y)
    best,loss,rms,lo,hi=c.grid(4000,45)
    z=np.linspace(lo-.4,hi+.4,980)
    vz=np.linspace(-1.,1.,191)[:,None]*np.sqrt(2*SYSTEM/z)
    st,l,r=c.profile(z,vz)
    ok=negative(st)&(l<loss+12)
    st,l=st[ok],l[ok]
    order=np.argsort(l)
    take=order if len(l)<=cap else order[np.linspace(0,len(l)-1,cap).astype(int)]
    return c.epoch,st[take],l[take]
def likely(st,epoch,ex):
    t=np.arange(ex.mjd.min()-1,ex.mjd.max()+12,10.)
    z=predict(st[::max(1,len(st)//60)],tdb(t)-epoch,observer(t,'W84'))[0]
    test=cKDTree(z.reshape(-1,3))
    for tag,p,r in pointings():
        if AS*test.query(vec(*r[:2]))[0]<(r[2]+.42)*3600:
            yield tag,p,r
def match(y,st,epoch,ex,key):
    d=[]
    for tag,path,point in likely(st,epoch,ex):
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        q=collect([(tag,path,point)],ex)
        mask=abs(q.V-y.V.median())<1.35
        mask&=np.min(abs(q.mjd.to_numpy()[:,None]-y.mjd.to_numpy()),axis=1)>.51
        d.append(q[mask])
    if not d:return
    u=pd.concat(d,ignore_index=True).drop_duplicates('id').sort_values('mjd').reset_index(drop=True)
    t,j=np.unique(u.mjd.to_numpy(),return_inverse=True)
    o=observer(t,'W84')
    v=vec(u.ra,u.dec)
    print(key,'cones',len(d),'rows',len(u),'dates',len(t),'states',len(st),flush=True)
    rows=[]
    # Use a coarse screening pass, then the full sample at each possible visit.
    for start in range(0,len(t),20):
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        iv=np.arange(start,min(start+20,len(t)))
        z=predict(st,tdb(t[iv])-epoch,o[iv])[0]
        for b,i in enumerate(iv):
            ix=np.flatnonzero(j==i)
            tree=cKDTree(z[:,b,:])
            delta,sel=tree.query(v[ix],distance_upper_bound=48./AS)
            keep=np.isfinite(delta)
            if not np.any(keep):continue
            h=u.iloc[ix[keep]].copy()
            h['sep']=delta[keep]*AS
            h['epoch']=epoch
            h[cols]=st[sel[keep]]
            rows.append(h)
    if not rows:return
    z=pd.concat(rows,ignore_index=True).sort_values('sep')
    z.to_csv(home/f'{key}-close.csv',index=False)
    print(key,'matched',len(z),sum(z.sep<1),sum(z.sep<3),flush=True)
    print(z.head(4)[['id','mjd','V','sep']].round(4).to_string(index=False),flush=True)
    return z
def refit(y,z,key):
    v=vec(y.ra,y.dec)
    t=tdb(y.mjd.to_numpy())
    o=observer(y.mjd.to_numpy(),'W84')
    rows=[]
    for j in range(0,len(z),480):
        a=z.iloc[j:j+480].copy()
        n=len(a)
        xyz=np.concatenate([np.tile(v,(n,1,1)),vec(a.ra,a.dec)[:,None,:]],axis=1)
        obs=np.concatenate([np.tile(o,(n,1,1)),observer(a.mjd.values,'W84')[:,None,:]],axis=1)
        dt=np.c_[np.tile(t,(n,1)),tdb(a.mjd.to_numpy())]-a.epoch.to_numpy()[:,None]
        s,rms=refine(a[cols].to_numpy(copy=True),dt,obs,xyz)
        a['rms']=rms
        a['r']=norm(s[:,:3])
        a['rel']=norm(s[:,3:])**2*a.r/(2*SYSTEM)
        a[cols]=s
        rows.append(a)
    x=pd.concat(rows,ignore_index=True).sort_values('rms')
    x.to_csv(home/f'{key}-fit.csv',index=False)
    print(key,'refined',len(x),'good',sum(x.rms<.21),flush=True)
    print(x.head(5)[['id','mjd','V','sep','r','rms','rel']].round(4).to_string(index=False),flush=True)
def run():
    home.mkdir(exist_ok=True)
    ex=all_visits()
    for key,y in cases():
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        if (home/f'{key}-fit.csv').exists():continue
        e,s,l=family(y)
        z=match(y,s,e,ex,key)
        if z is not None:refit(y,z,key)
if __name__=='__main__':run()
