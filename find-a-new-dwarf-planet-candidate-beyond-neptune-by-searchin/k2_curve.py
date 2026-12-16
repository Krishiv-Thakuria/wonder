"""Follow the curvature of the three repeat K2 signals. Offsets are native pixels."""
from k2_holdout import *
from sky import MU,planet,drift,elements
from scipy.optimize import minimize
arc=hold/'curve'
zero=57564.534
region=np.s_[550:930,356:1086]
def spline():
    d=pd.read_csv(packet/'kepler.csv')
    return CubicSpline(d.tdb.to_numpy(),d[['x','y','z']].to_numpy(),extrapolate=False)
def freeze_maps():
    paths=[root/f'{k}.npz' for k in np.r_[keys()[:25],keys()[32:43]]]
    f=Field(rect=region,paths=paths)
    assert len(f.t)==36
    z=pd.read_csv(hold/'wide.csv')
    p,w,diag=process(f.a,10)
    xy=coords(f,z,spline())
    anchor=np.rint(xy).astype(int)
    i,j=np.mgrid[-18:33,-18:51]
    tiles=[]
    for a,b in zip(p,anchor):
        xx=b[:,0,None,None]+j
        yy=b[:,1,None,None]+i
        good=(xx>=0)&(xx<a.shape[1])&(yy>=0)&(yy<a.shape[0])
        tiles.append(np.where(good,a[yy.clip(0,a.shape[0]-1),xx.clip(0,a.shape[1]-1)],0.))
    maps=np.stack(tiles)
    meta=[]
    for path in sorted(paths):
        with np.load(path,allow_pickle=False) as d:
            meta.append(dict(index=int(d['index']),sha256=str(d['sha256']),tdb=float(d['tdb']),frame=str(d['filename'])))
    arc.mkdir(exist_ok=True)
    pd.DataFrame(meta).to_csv(arc/'times.csv',index=False)
    np.savez_compressed(arc/'cutouts.npz',maps=maps,xy=xy-anchor+18.,
             origin=anchor+[f.x-18,f.y-18],header=np.array([h.tostring() for h in f.h]),t=f.t)

def init_curve(p,u,t,window=None):
    # Search detector offsets and their linear and quadratic terms over the first
    # 2.05 days only. No forced assumption of orbital distance in this step.
    good=t<1.15 if window is None else window
    if window is None:assert good.sum()==23
    t=t[good]
    u=u[good]
    p=p[good]
    def scores(x):
        b=x.reshape(-1,3,2)
        val=np.zeros(len(b))
        for d,r,g in zip(t,u,p):
            q=r+b[:,0]+d*b[:,1]+.5*d*d*b[:,2]
            val+=np.clip(map_coordinates(g,q.T[::-1],order=1),-4.,8.)
        return val
    trials=np.mgrid[-1:2,-1:2,-4:5,-4:5,-4:10,-5:6].reshape(6,-1).T
    best=trials[scores(trials).argmax()]
    return minimize(lambda x:-scores(x)[0],best.astype(float),method='Powell',
          bounds=list(zip(best-1.5,best+1.5))).x.reshape(3,2)

def measure(maps,curve,t):
    # The width of the matched peak is approximately one pixel. Reject weak
    # visits and keep the measured location within the local window.
    rows=[]
    for k,(m,pt) in enumerate(zip(maps,curve)):
        x,y=pt
        if x<4 or x>m.shape[1]-5 or y<4 or y>m.shape[0]-5:continue
        a,b=np.round(pt).astype(int)
        w=m[b-3:b+4,a-3:a+4].astype(float)
        j,i=np.mgrid[-3:4,-3:4]
        s=np.stack([i+a,j+b],axis=-1)
        d=norm(s-pt)
        top=np.max(w[d<2.15])
        if top<3.:continue
        use=np.maximum(w-.8,0.)*np.exp(-.5*(d/1.85)**2)
        c=(use[:,:,None]*s).sum(axis=(0,1))/use.sum()
        if norm(c-pt)<1.8:rows.append(dict(k=k,px=c[0],py=c[1],peak=top,t=t[k]))
    return pd.DataFrame(rows)

def track(maps,nom,t,headers,orig):
    dt=t-zero
    design=np.c_[np.ones_like(dt),dt,.5*dt**2]
    b=init_curve(maps,nom,dt)
    for limit in (1.15,1.7,2.4,3.1,3.6,3.6):
        a=measure(maps,nom+design@b,t)
        use=a[a.t-zero<limit]
        j=use.k.to_numpy()
        if len(j)<8:raise ValueError('too few detections')
        b=np.linalg.lstsq(design[j],use[['px','py']].to_numpy()-nom[j],rcond=None)[0]
    print('curve offsets',b.round(3).tolist(),'measured',len(a))
    u=[]
    for r in a.itertuples():
        w=wcs(fits.Header.fromstring(str(headers[r.k])))
        u.append(w.all_pix2world([orig[r.k]+[r.px,r.py]],0)[0])
    a['ra'],a['dec']=np.array(u).T
    return a

def propagate(s,epoch,t,craft):
    # Heliocentric elliptic motion. Account for Kepler's own position,
    # Sun barycentric motion and light travel. Sun position is interpolated
    # linearly over the light time only.
    b=planet(t,10)
    vel=(planet(t+.05,10)-planet(t-.05,10))/.1
    dt=t[None,:]-epoch[:,None]
    tau=np.zeros_like(dt)
    for i in range(4):
        line=drift(s[:,None,:],dt-tau,MU)+b-vel*tau[:,:,None]-craft
        tau=norm(line)/C
    return unit(line),norm(line),dt-tau

def profile(a,grid,rv=23):
    t=a.t.to_numpy()
    craft=spline()(t)
    u=vec(a.ra,a.dec)
    ref=t.mean()
    center=basis(unit(u.mean(axis=0)))
    v=u@center.T
    rho=np.repeat(grid,rv)
    epoch=ref-rho/C
    sun=planet(t,10)
    obs=(craft-sun)@center.T
    z=rho+((spline()(ref)-planet(ref,10))@center[2])
    r=norm(spline()(ref)-planet(ref,10)+rho[:,None]*center[2])
    vz=np.tile(np.linspace(-.997,.997,rv),len(grid))*np.sqrt(2.*MU/r)
    lag=t-ref
    d=(z[:,None]+lag*vz[:,None]-obs[:,2])/v[:,2]
    y=obs[None,:,:2]+v[None,:,:2]*d[:,:,None]
    design=np.c_[np.ones_like(lag),lag]
    lin=np.linalg.pinv(design)
    fit=lin@y
    s=(np.concatenate([fit,np.c_[z,vz][:,:,None]],axis=2)@center).reshape(-1,6)
    for j in range(6):
        good=(norm(s[:,3:])**2*norm(s[:,:3])<2.*MU)
        s,rho,epoch,vz=s[good],rho[good],epoch[good],vz[good]
        if not len(s):return pd.DataFrame()
        pred,d,dt=propagate(s,epoch,t,craft)
        err=u-pred
        if j==5:break
        adjust=lin@((err@center[:2].T)*d[:,:,None])
        s+=(adjust@center[:2]).reshape(-1,6)
    table=pd.DataFrame(s,columns=cols)
    table['epoch']=epoch
    table['rho']=rho
    table['r']=norm(s[:,:3])
    table['los_velocity']=vz
    table['rms']=AS*np.sqrt((norm(err)**2).mean(axis=1))
    return table

def replay_curves(save=False):
    data=np.load(arc/'cutouts.npz',allow_pickle=False)
    ids=pd.read_csv(arc/'times.csv')['index'].to_numpy()
    t=data['t']
    out=[];fits_out=[]
    for k in range(3):
        print('path',k+1,flush=True)
        a=track(data['maps'][:,k],data['xy'][:,k],t,data['header'],data['origin'][:,k])
        a['index']=ids[a.k.to_numpy()]
        a['trial']=k+1
        out.append(a)
        for region,grid in [('near',np.geomspace(.4,10.,240)),('distant',np.geomspace(25.,300.,94))]:
            s=profile(a,grid)
            if not len(s):
                print(region,'no bound grid points');continue
            best=s.nsmallest(1,'rms').copy()
            best['trial']=k+1;best['region']=region
            fits_out.append(best)
            print(region,len(s),best[['rho','r','rms']].to_numpy().round(3))
    a=pd.concat(out,ignore_index=True)
    b=pd.concat(fits_out,ignore_index=True)
    # Verify the exported states, including all three Cartesian velocities,
    # against their measurement residuals before writing forecasts.
    for row in b.itertuples():
        points=a[a.trial==row.trial]
        tt=points.t.to_numpy()
        state=np.array([[getattr(row,c) for c in cols]])
        model=propagate(state,np.array([row.epoch]),tt,spline()(tt))[0][0]
        resid=AS*norm(model-vec(points.ra,points.dec))
        assert abs(np.sqrt(np.mean(resid**2))-row.rms)<.0001
    if save:
        a.to_csv(arc/'positions.csv',index=False)
        b.to_csv(arc/'profiles.csv',index=False)
    return a,b
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze_maps()
    replay_curves('--freeze' in sys.argv)
