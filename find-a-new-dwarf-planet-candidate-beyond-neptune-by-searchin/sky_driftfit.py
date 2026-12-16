"""Test motion and its time reversal using the actual Q55 pointing times."""
from sky_drift import *
from sky import lonlat
from known import Catalog
from orbit import Fit
from proximity import state

def ready(size=68):
    d=pd.read_csv(drift/'selection.csv.gz')
    for j,b,q in grouped(d,size):
        if not file(q).exists():continue
        yield j,b,pd.read_csv(file(q))
def measure(x):
    y=x.rename(columns={'ra_img':'ra','decl_img':'dec'}).copy()
    y['mjd']=y.date+y.exp_time/172800.
    y['V']=y.mag_psf+y['filter'].str.strip().str.lower().map({'g':-.43,'r':.30,'i':.54,'z':.68})
    y['sig']=np.hypot(.095,.77*y.e_mag_psf)
    good=(y['flags']<4)&(y.img_qual<4)&y.V.between(14.5,23.7)&y.e_mag_psf.between(.001,.32)
    y=y[good].sort_values(['object_id','mjd','sig']).drop_duplicates(['object_id','image_id'])
    return y.reset_index(drop=True)

def fit(y,b):
    # Use vectorized per-source sums to center at each weighted mean.
    if not len(y):return pd.DataFrame()
    ids,first,inv,n=np.unique(y.object_id.to_numpy(),return_index=True,return_inverse=True,return_counts=True)
    assert np.all(np.diff(first)>0)
    def total(a):return np.add.reduceat(a,first,axis=0)
    t=y.mjd.to_numpy()
    w=1/y.sig.to_numpy()**2
    wsum=total(w)
    t0=total(w*t)/wsum
    dt=24*(t-t0[inv])
    span=24*(np.maximum.reduceat(t,first)-np.minimum.reduceat(t,first))
    u=vec(y.ra,y.dec)
    center=unit(total(w[:,None]*u))
    B=basis(center)[:,:2]
    r=AS*np.einsum('nij,nj->ni',B[inv],u-center[inv])
    denom=np.maximum(total(w*dt**2),1.e-15)
    c=dt*w/denom[inv]
    v=total(r*c[:,None])
    rr=norm(r-v[inv]*dt[:,None])
    red=total(rr**2*w)/np.maximum(1,2*n-4)
    err=np.sqrt(np.maximum(red,1)/denom)
    tm,indices=np.unique(t,return_inverse=True)
    obs=observer(tm,site)[indices]
    O=total(obs*w[:,None])/wsum[:,None]
    dv=total((obs-O[inv])*c[:,None])
    ref=-AS*np.einsum('nij,nj->ni',B,dv)
    ra,dec=lonlat(center)
    m=y.V.to_numpy()
    spread=np.maximum.reduceat(m,first)-np.minimum.reduceat(m,first)
    V=y.groupby('object_id').V.median().reindex(ids).to_numpy()
    a=pd.DataFrame(dict(object_id=ids,ra=ra,dec=dec,mjd=t0,span=span,n=n,V=V,spread=spread,
       vx=v[:,0],vy=v[:,1],err=err,sig=norm(v)/err,smooth=red,rms=np.sqrt(total(rr**2)/n),
       maxerr=np.maximum.reduceat(rr,first),ra0=ref[:,0],dec0=ref[:,1]))
    a['tile']=b.set_index('object_id').loc[ids].tile.to_numpy()
    grid=np.geomspace(28.,880.,510)
    z=(O*center).sum(axis=1)[:,None]
    rho=np.sqrt(grid**2-(O*O).sum(axis=1)[:,None]+z**2)-z
    arc=ref[:,None]/rho[:,:,None]
    esc=AS*np.sqrt(2*SYSTEM/grid)/rho/24.
    H=V[:,None]-5*np.log10(grid*rho)
    for sign,key in [(1.,'normal'),(-1.,'reverse')]:
        loss=(norm(v[:,None]*sign-arc)-esc)/err[:,None]
        ok=loss<2.6
        a[key]=loss.min(axis=1)
        if sign>0:
            a['hi']=np.where(ok,grid,0.).max(axis=1)
            a['lo']=np.where(ok,grid,np.inf).min(axis=1)
            a['hmin']=np.where(ok,H,np.inf).min(axis=1)
            a['hmax']=np.where(ok,H,-np.inf).max(axis=1)
    return a[(a.span>.25)&(a.span<11.)&(a.n>=2)]
def selected(t):
    return t[(t.smooth<3.6)&(t.spread<1.12)&(t.sig>3.2)&(t.maxerr<.66)].sort_values('sig',ascending=False)
def tabulate(blocks):
    if not blocks:return
    t=pd.concat(blocks,ignore_index=True)
    q=selected(t)
    a=q[q.normal<2.6]
    print('resolved',len(t),'significant',len(q),'admitted',len(a),'reverse',sum(q.reverse<2.6),
          'bright',sum(a.hmin<5.8),'at least 3',sum(a.n>=3),flush=True)
    return a
def inspect(m,x,c):
    rec=[]
    for r in m.itertuples():
        name,rough=c.near(r.mjd,site,r.ra,r.dec,1)[0]
        worst=np.nan
        if rough<450.:
            y=x[x.object_id==r.object_id]
            j=np.flatnonzero(c.name==name).item()
            h=Fit(y.mjd,site,y.ra,y.dec,y.sig,epoch=c.t[j])
            u=h.evaluate(state(c,j),h.t,h.obs)[0]
            worst=max(norm(u-vec(y.ra,y.dec))*AS)
        rec.append(dict(object_id=r.object_id,body=name,rough=rough,worst=worst))
    if rec:return m.merge(pd.DataFrame(rec),on='object_id')

def run(size=68):
    parts=[];full=[]
    for j,b,raw in ready(size):
        if stop():break
        x=measure(raw)
        a=fit(x,b)
        if len(a):
            parts.append(a)
            full.append(x)
    q=tabulate(parts)
    if q is None:return
    pd.concat(parts).to_csv(drift/'rates.csv.gz',index=False)
    if not len(q):return
    y=pd.concat(full,ignore_index=True)
    y=y[y.object_id.isin(q.object_id)]
    r=inspect(q,y,Catalog())
    r.to_csv(drift/'assessed.csv',index=False)
    y.to_csv(drift/'points.csv.gz',index=False)
    print(r[['object_id','tile','n','V','span','sig','vx','vy','lo','hi','hmin','hmax','body','worst']].head(14).round(3).to_string(index=False))
if __name__=='__main__':run()
