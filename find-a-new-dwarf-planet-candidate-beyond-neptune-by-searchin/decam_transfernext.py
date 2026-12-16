"""Predict a further motion group at every available epoch, including across field boundaries."""
from decam_transferfit import *
from orbit import Fit
from sky import dot
offsets=[(0,0),(180,0),(-180,0),(0,180),(0,-180)]
def candidates(t,pool,obs,times,dirs,g):
    state=t[statecols].to_numpy(float)
    # A loose physical cone is an optimization only. Check its boundary explicitly.
    near=norm(dirs-unit(state[:3]))<.65
    j=np.flatnonzero(near)
    if not len(j):return
    at=g.integrate(state,t.epoch,times.min()-8,times.max()+1)
    grid=np.arange(np.floor(times.min())-10,np.ceil(times.max())+30,19.)
    body=CubicSpline(grid,at(grid)[:,:3])
    ts=times[j]
    for _ in range(3):
        delta=body(ts)-obs[j]
        ts=times[j]-norm(delta)/C
    predicted=unit(delta)
    assert np.max(norm(predicted-unit(state[:3])))<.64
    sep=norm(dirs[j]-predicted)*AS
    pick=j[sep<255]
    if not len(pick):return
    pick=pick[~pool.id.iloc[pick].isin(t.ids.split()).to_numpy()]
    if not len(pick):return
    return pick
def examine(r,b,x,g):
    t=b.mjd.to_numpy()
    b=b.copy()
    gap=abs(t[:,None]-x.mjd.to_numpy()).min(axis=1)
    b['gap']=gap
    b=b[(gap>.65)&(abs(b.V-x.V.median())<1.65)]
    if not len(b):return []
    f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=r.epoch)
    f.g=g
    f.solve(r[statecols].to_numpy(float))
    t=b.mjd.to_numpy()
    u,cov,rho=f.predict(t,'W84')
    k=vec(*u.T)
    axis=basis(k)[:,:2]
    z=AS*np.einsum('nij,nj->ni',axis,vec(b.ra,b.dec)-k)
    def at(days):
        return f.evaluate(f.state,tdb(t+days),observer(t+days,'W84'))[0]
    w=AS*np.einsum('nij,nj->ni',axis,at(.002)-at(-.002))/(24*.004)
    b['rate_error']=norm(w-b[['vx','vy']].to_numpy())/np.hypot(.055,b.err)
    b['vDiff']=abs(b.V-x.V.median())
    b['major']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    prec=np.linalg.inv(cov+np.eye(2)*.20**2)
    frames=[]
    for j,offset in enumerate(offsets):
        delta=z-offset
        b['scaled']=np.sqrt(np.einsum('ni,nij,nj->n',delta,prec,delta))
        b['sep']=norm(delta)
        use=b.sep<72.
        if use.any():
            y=b[use].copy()
            y['control']=j
            y['idx']=r.idx
            y['ids']=r.ids
            y['H']=r.H
            y['distance']=r.r
            y['p']=r.p
            y['pass4']=(y.rate_error<4)&(y.scaled<5.)&(y.vDiff<1.15)
            frames.append(y)
    return frames

def run():
    a=pd.read_csv(out/'fits.csv')
    t=a[(a.p>.001)&(a.e<1)&(a.q>12)&(a.H<6.85)&(a.spread<2.1)]
    pool=catalog()
    print(len(t),'initial fits',len(pool),'test times',flush=True)
    m=raw(set(' '.join(t.ids).split()))
    ex=all_visits()
    u=timed(m[m.exposure.isin(ex.exposure)],ex)
    obs=observer(pool.mjd.to_numpy(),'W84')
    times=tdb(pool.mjd.to_numpy())
    dirs=vec(pool.ra,pool.dec)
    g=Gravity(55000.,62000.)
    frames=[]
    for i,(_,r) in enumerate(t.iterrows()):
        if stop():return
        idx=candidates(r,pool,obs,times,dirs,g)
        if idx is None:continue
        x=u[u.objectid.isin(r.ids.split())]
        assert len(x)==r.n
        frames+=examine(r,pool.iloc[idx],x,g)
        if i%25==0:print('checked',i,'sets',len(frames),flush=True)
    if not frames:
        print('no matches')
        return
    h=pd.concat(frames,ignore_index=True)
    h.to_csv(out/'next.csv',index=False)
    print(h.groupby('control').pass4.agg(['sum','size']))
    cols=['ids','id','sep','major','scaled','vDiff','rate_error','gap','H','distance','pass4']
    print(h[h.control==0].nsmallest(10,'scaled')[cols].round(3).to_string(index=False))
if __name__=='__main__':run()
