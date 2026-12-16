"""Require Rubin motion consistent with DECam rather than just an apparent position."""
from decam_junelong import *
from sky import dot

def screen(x,h,d):
    times,idx=np.unique(d.mjd.to_numpy(),return_inverse=True)
    epoch=pd.read_csv(p/'constrained.csv').epoch.iat[0]
    t=np.r_[x.mjd.to_numpy(),times]
    sites=np.array(['W84']*len(x)+['X05']*len(times))
    o=observer(t,sites)
    dt=tdb(t)-epoch
    rows=[]
    data=vec(d.ra,d.dec)
    trees=[cKDTree(data[idx==j]) for j in range(len(times))]
    indices=[np.flatnonzero(idx==j) for j in range(len(times))]
    for i in range(0,len(h),144):
        if (ROOT/'halt').exists():break
        q=h.iloc[i:i+144]
        z=q[statecols].to_numpy()
        start=np.searchsorted(times,q.mjd.to_numpy())
        n=np.arange(len(q))
        a=predict(z,dt,o)[0]
        f=basis(a)[:,:,:2]
        changes=[]
        for step in np.diag([1.e-6]*3+[3.e-10]*3):
            zp=z+step
            ok=negative(zp)
            sign=np.where(ok,1.,-1.)
            zp=z+step*sign[:,None]
            alt=predict(zp,dt,o)[0]
            changes.append((alt-a)*AS/(norm(step)*sign[:,None,None]))
        J=f@np.stack(changes,axis=-1)
        A=J[:,:len(x)]/x.sig.to_numpy()[None,:,None,None]
        S=J[n,len(x)+start]/q.sig.to_numpy()[:,None,None]
        W=np.concatenate([A.reshape(len(q),-1,6),S],axis=1)
        inv=np.linalg.pinv(W,rcond=1.e-12)
        # Condition on that position and extrapolate the relative displacement.
        j=J[:,len(x):]-J[n,len(x)+start,None]
        r=j@inv[:,None]
        spread=np.sqrt(np.linalg.eigvalsh(r@r.swapaxes(-1,-2))[:,:,1])
        centers=a[:,len(x):]-a[n,len(x)+start,None]+vec(q.ra,q.dec)[:,None]
        for j in range(len(times)):
            sep,k=trees[j].query(centers[:,j])
            sep=sep*AS
            dt0=times[j]-times[start]
            sigma=np.hypot(.245,spread[:,j])
            for b in np.flatnonzero((abs(dt0)>.004)&(sep<sigma*5.+.22)):
                v=d.iloc[indices[j][k[b]]]
                w=q.iloc[b]
                if abs(v.V-w.V)>1.35:continue
                rows.append(dict(seed=w.id,other=v.id,dt=dt0[b],score=sep[b]/sigma[b],sep=sep[b],sigma=sigma[b],
                    V1=w.V,V2=v.V,loss=w.loss,epoch=epoch,**dict(zip(statecols,z[b]))))
    if rows:
        u=pd.DataFrame(rows).sort_values('score')
        u['key']=[' '.join(sorted([a,b])) for a,b in zip(u.seed,u.other)]
        return u.drop_duplicates('key')
    return pd.DataFrame()

def test(x,d,u):
    g=Gravity(54000.,62200.)
    results=[]
    for _,r in u.iterrows():
        if (ROOT/'halt').exists() or (home/'stop').exists():return
        b=d[d.id.isin([r.seed,r.other])]
        a=pd.concat([x,b],ignore_index=True)
        f=Fit(a.mjd,a.code.to_numpy(),a.ra,a.dec,a.sig,epoch=r.epoch)
        f.g=g
        try:f.solve(r[statecols].to_numpy(float))
        except (ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        if el['e']>=1 or f.chi2>60. or el['q']<13:continue
        results.append(dict(seed=r.seed,other=r.other,dt=r['dt'],score=r.score,sep=r.sep,sigma=r.sigma,
            V1=r.V1,V2=r.V2,H=x.V.median()-10*np.log10(el['r']),rms=f.rms,chi=f.chi2,
            maxerr=max(norm(f.res)),rubin=max(norm(f.res[-2:])),epoch=f.epoch,**el,**dict(zip(statecols,f.state))))
    if results:return pd.DataFrame(results).sort_values('chi')

def trial(key):
    x,_,_,_=inputs()
    s=pd.read_csv(p/'constrained.csv')
    d=alerts()
    d=d[d.V.between(21.0,24.10)].reset_index(drop=True)
    q=search(x,s[s.delta<14],d)
    print('positive candidates',len(q),flush=True)
    if not len(q):return
    q.to_csv(home/(key+'-init.csv.gz'),index=False)
    u=screen(x,q,d)
    print('paired',len(u),flush=True)
    if not len(u):return
    u.to_csv(home/(key+'-pairs.csv'),index=False)
    out=test(x,d,u.head(180))
    if out is None:return
    out.to_csv(home/(key+'-fits.csv'),index=False)
    print('pass',len(out),flush=True)
    print(out[['seed','other','dt','score','V1','V2','H','q','r','chi','rubin']].head(8).round(3).to_string(index=False),flush=True)
if __name__=='__main__':trial(sys.argv[1])
