"""Allow the best measured motion to fall outside the escape-speed circle."""
from decam_fragmentomit import *
from sky import C
from season_fifth import negative
def constrained(x,low=29.,high=650.,nr=720,nv=29):
    # Fixed barycentric line-of-sight distance and radial velocity. The local
    # least-squares design is shared between both coordinates, so the speed
    # constraint projects the fitted transverse velocity onto a disk. The
    # position intercept is recentered at the weighted mean emission time.
    truth=vec(x.ra,x.dec)
    axes=basis(unit(truth.mean(axis=0)))
    v=truth@axes.T
    t=tdb(x.mjd.to_numpy())
    epoch=t.mean()
    o=observer(x.mjd.to_numpy(),'W84')
    p=o@axes.T
    w=x.sig.to_numpy()**-2
    r=np.geomspace(low,high,nr)
    z=np.repeat(r,nv)
    vr=(np.sqrt(2*SYSTEM/r[:,None])*np.linspace(-.98,.98,nv)).ravel()
    tau=t-epoch-z[:,None]/C
    for _ in range(3):
        rho=(z[:,None]+vr[:,None]*tau-p[:,2])/v[:,2]
        tau=t-epoch-rho/C
    xy=p[None,:,:2]+rho[:,:,None]*v[None,:,:2]
    design=np.stack([np.ones_like(tau),tau],axis=2)
    atw=design.swapaxes(1,2)*w
    inv=np.linalg.solve(atw@design,atw)
    par=inv@xy
    mean=tau@w/w.sum()
    for j in range(5):
        distance=np.hypot(z,norm(par[:,0]))
        limit=np.sqrt(np.maximum(0.,.99998*2*SYSTEM/distance-vr**2))
        scale=np.minimum(1.,limit/np.maximum(norm(par[:,1]),1.e-15))
        par[:,0]+=par[:,1]*((1.-scale)*mean)[:,None]
        par[:,1]*=scale[:,None]
        s=(np.concatenate([par,np.c_[z,vr][:,:,None]],axis=2)@axes).reshape(-1,6)
        u,dist,_=predict(s,t-epoch,o)
        err=truth-u
        if j<4:par+=inv@((err@axes[:2].T)*dist[:,:,None])
    ok=negative(s)
    sep=AS*norm(err[ok])
    a=pd.DataFrame(s[ok],columns=statecols)
    a['r']=norm(s[ok,:3])
    a['chi']=sep**2@w
    a['delta']=a.chi-a.chi.min()
    a['rms']=np.sqrt((sep**2).mean(axis=1))
    a['max']=sep.max(axis=1)
    a['H']=x.V.median()-5*np.log10(a.r*dist[ok].mean(axis=1))
    a['epoch']=epoch
    return a.sort_values('chi').reset_index(drop=True)
def test_one(i,k,ex):
    w=store/str(i)
    r=pd.read_csv(w/'rates.csv').set_index('k').loc[k]
    m=pd.read_csv(w/'measure.csv.gz')
    x=timed(m[m.objectid.isin(r.ids.split())],ex)
    a=constrained(x)
    b=a[a.delta<9]
    s=b.iloc[0]
    print(i,k,'chi rms max r H',np.round([s.chi,s.rms,s['max'],s.r,s.H],4),'range',np.round([b.r.min(),b.r.max()],3),flush=True)
    u=predict(s[statecols].to_numpy(float)[None],tdb(x.mjd.to_numpy())-s.epoch,observer(x.mjd.to_numpy(),'W84'))[0][0]
    print('position residuals',np.round(AS*norm(u-vec(x.ra,x.dec)),3),flush=True)
    return x,b
if __name__=='__main__':
    ex=all_visits()
    for i,k in [(11,2),(9,33),(9,36)]:test_one(i,k,ex)
