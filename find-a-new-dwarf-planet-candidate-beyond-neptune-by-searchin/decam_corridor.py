"""Trace the admissible distance and radial-speed range into every DECam season."""
from decam_bulge import *
from scipy.spatial import cKDTree
from season_fifth import negative
def cloud(d,step=.075,n=15):
    x=arc(d)
    z=np.arange(35.,58.,step)
    vz=np.linspace(-1,1,n)[:,None]*np.sqrt(2*SYSTEM/z)
    st,loss,rms=x.profile(z,vz)
    ok=negative(st)
    return st[ok],x.epoch,loss[ok]
def windows(d,ex,st,epoch):
    u=ex[(abs(ex.dec-d.dec.mean())<12.)&(abs(ex.ra-d.ra.mean())<20.)].copy()
    u['mid']=u.mjd+u.exptime/172800.
    u=u[~u.mid.astype(int).isin(d.mjd.astype(int))].copy()
    u=u[(u.depth95+u['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1})>21.4)&(u.fwhm<2.7)].reset_index(drop=True)
    print('visits',len(u),flush=True)
    t=tdb(u.mid.to_numpy())-epoch
    o=observer(u.mid.to_numpy(),'W84')
    p=vec(u.ra,u.dec)
    ok=np.zeros(len(u))
    low=np.zeros(len(u))
    high=np.zeros(len(u))
    radius=np.zeros(len(u))
    for i in range(0,len(u),96):
        a=slice(i,i+96)
        z=predict(st,t[a],o[a])[0]
        sep=AS*norm(z-p[a])/3600.
        hits=sep<1.09
        r=norm(st[:,:3])[:,None]
        ok[a]=np.mean(hits,axis=0)
        low[a]=np.min(np.where(hits,r,np.inf),axis=0)
        high[a]=np.max(np.where(hits,r,-np.inf),axis=0)
        radius[a]=np.min(sep,axis=0)
    u['fraction']=ok
    u['lo']=low
    u['hi']=high
    u['sep']=radius
    h=u[ok>0].copy()
    h['night']=h.mid.astype(int)
    h.to_csv(target/'windows.csv',index=False)
    print('coverage',len(h),'nights',h.night.nunique(),flush=True)
    print(h.groupby('night').agg(n=('mid','size'),best=('depth95','max'),bands=('filter',lambda a:''.join(sorted(set(a)))),lo=('lo','min'),hi=('hi','max'),frac=('fraction','max')).sort_values('frac',ascending=False).head(25).round(3).to_string(),flush=True)
    return h
def paths():
    D=group()
    ex=all_visits()
    st,epoch,loss=cloud(D,.15,11)
    print('states',len(st),'rms range',np.sqrt(np.array([loss.min(),loss.max()])/len(D))*.15,flush=True)
    h=windows(D,ex,st,epoch)
    point=vec(h.ra,h.dec)
    fields=[]
    for tag,path,r in pointings():
        if min(AS*norm(point-vec(*r[:2]))/3600.)>r[2]+1.32:continue
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        d=collect([(tag,path,r)],ex)
        q=d[d.mjd.astype(int).isin(h.night)&(abs(d.V-D.V.median())<1.65)].copy()
        if len(q):fields.append(q)
    u=pd.concat(fields,ignore_index=True).drop_duplicates('id').sort_values('mjd')
    u.to_csv(target/'window-positions.csv.gz',index=False)
    print('measurements',len(u),u.groupby('field').size().to_dict(),flush=True)
    st,epoch,loss=cloud(D,.055,21)
    found=[]
    for night,b in u.groupby(u.mjd.astype(int)):
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        x=vec(b.ra,b.dec)
        t,j=np.unique(b.mjd,return_inverse=True)
        o=observer(t,'W84')
        for k,utc in enumerate(t):
            delta=np.array([tdb(utc)-epoch])
            v=predict(st,delta,o[k:k+1])[0][:,0]
            ids=np.flatnonzero(j==k)
            ds,ix=cKDTree(v).query(x[ids],distance_upper_bound=44./AS)
            ok=np.isfinite(ds)
            if not np.any(ok):continue
            a=b.iloc[ids[ok]].copy()
            a['gap']=ds[ok]*AS
            a['epoch']=epoch
            a['r']=norm(st[ix[ok],:3])
            a[cols]=st[ix[ok]]
            found.append(a)
    if found:
        v=pd.concat(found,ignore_index=True).sort_values('gap')
        v.to_csv(target/'close.csv',index=False)
        print('close',len(v),'within 4',sum(v.gap<4),flush=True)
        print(v.head(10)[['id','field','mjd','V','r','gap']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':paths()
