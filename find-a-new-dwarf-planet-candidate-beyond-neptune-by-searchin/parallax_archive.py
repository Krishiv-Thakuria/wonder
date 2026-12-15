"""Predict ungrouped ITF measurements, including returns under the original labels."""
from parallax_sitefit import *
from sky import earth,unit
from scipy.interpolate import CubicSpline
def index(a):
    # Sort by day and declination. Use the narrow range around each
    # predicted declination before computing the spherical distances.
    k=np.floor(a['mjd'])*256+a['dec']
    j=k.argsort(kind='quicksort')
    return k[j],j
def matches(f,key,order,a,t,tt,o):
    u,_,_=f.evaluate(f.state,tt,o)
    dec=np.rad2deg(np.arcsin(u[:,2]))
    lim=np.maximum(abs(np.gradient(dec)),.06)*.7+.09
    val=np.floor(t)*256+dec
    left=key.searchsorted(val-lim)
    right=key.searchsorted(val+lim)
    n=right-left
    ii=order[np.arange(sum(n))+np.repeat(left-(n.cumsum()-n),n)]
    b=a[ii]
    seen=CubicSpline(t,u)(b['mjd'])
    sep=AS*norm(seen-vec(b['ra'],b['dec']))
    return b[sep<150.]
def evaluate(f,b):
    rd,c,_=f.predict(b['mjd'],b['code'])
    v=vec(*rd.T)
    xy=AS*np.einsum('nij,nj->ni',basis(v)[:,:2],vec(b['ra'],b['dec'])-v)
    x=pd.DataFrame(b)
    for k in ['name','code','band']:x[k]=x[k].str.decode('ascii').str.strip()
    x['sep']=norm(xy)
    x['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    x['z']=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(c+np.eye(2)*.30**2),xy))
    return x.drop_duplicates(['name','mjd','code','ra','dec'])
def related(a,names):
    z=[]
    for i in range(0,len(a),180000):
        b=a[i:i+180000]
        z.append(b[np.isin(b['name'],names)])
    return np.concatenate(z)
def run():
    d,w=combined()
    v=pd.read_csv(folder/'final.csv')
    sun=Gravity(48480.,61800.)
    # Main ITF plus new optical positions in the third snapshot.
    raw=rows()
    added=np.fromfile(root/'added.bin',dtype=dtype)
    groups=np.unique(np.fromstring(' '.join(v.ids),sep=' ',dtype=int))
    labels=w['name'][d.loc[groups].start.to_numpy()]
    known=np.r_[related(raw,labels),related(added,labels)]
    print('positions with shared labels',len(known),flush=True)
    key,order=index(raw)
    t=np.arange(49300.5,61420.,1.)
    tt=tdb(t)
    o=earth(tt)
    records=[];test=[];other=[]
    for i,r in v.sort_values('p',ascending=False).iterrows():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        assert r.trial==i
        z=d.loc[list(map(int,r.ids.split()))]
        b=positions(z,w)
        v.loc[i,'H']=np.nanmedian(b.V-5*np.log10(r.r*norm(r[cols[:3]].to_numpy(float)-observer(b.mjd.to_numpy(),b.code.to_numpy()))))
        if r.p<.0001 or r.e>=1.:continue
        f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,noise(b.code),epoch=r.epoch)
        f.g=sun
        f.state=r[cols].to_numpy(float)
        u,du,_=f.evaluate(f.state,f.t,f.obs)
        jac=AS*np.einsum('nij,njk->nik',f.axes,du)
        J=(jac/f.sigma[:,None,None]).reshape(-1,6)
        f.cov=np.linalg.inv(J.T@J)
        y=matches(f,key,order,raw,t,tt,o)
        q=known[np.isin(known['name'],w['name'][z.start.to_numpy()])]
        y=np.unique(np.r_[y,q,added])
        y=y[(y['mjd']>=49300)&(y['mjd']<61420)]
        # All recent added positions are tested separately from the old
        # archive. Remove any position used to determine this orbit.
        islabel=np.isin(y['name'],w['name'][z.start.to_numpy()])
        coarse=norm(vec(y['ra'],y['dec'])-vec(z.ra.iloc[1],z.dec.iloc[1]))*AS
        y=y[islabel|(coarse<3600*(12.+abs(y['mjd']-z.mjd.iloc[1])*.012))]
        y=y[np.min(abs(y['mjd'][:,None]-b.mjd.to_numpy()),axis=1)>.45]
        if not len(y):continue
        x=evaluate(f,y)
        x['trial']=i
        x['same']=x.name.isin(z.name)
        x['known_site']=x.code.isin([s.decode() for s in stations()])
        close=x[(x.sep<4)|(x.z<5)]
        shared=x[x.same]
        if len(close):
            test.append(close)
            print('hit',i,r.groups,len(close),close.z.min(),close.sep.min(),' '.join(close.name.unique())[:80],flush=True)
        if len(shared):other.append(shared)
        records.append(dict(trial=i,n=len(x),hits=len(close),same=len(shared),bad_label=sum(shared.z>8),
            best=x.z.min(),closest=x.sep.min()))
        if len(records)%30==0:print('checked',len(records),flush=True)
    v.to_csv(folder/'fixed.csv',index=False)
    pd.DataFrame(records).to_csv(folder/'audit.csv',index=False)
    for group,name in [(test,'predicted'),(other,'shared')]:
        if group:pd.concat(group,ignore_index=True).to_csv(folder/(name+'.csv'),index=False)
if __name__=='__main__':run()
