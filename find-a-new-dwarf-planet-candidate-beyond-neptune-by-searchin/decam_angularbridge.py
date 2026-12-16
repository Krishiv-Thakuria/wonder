"""Use inexpensive two-body updates to nominate other-season pairs for full gravitational fitting."""
from canfind_link import prepare,statecols,AS,norm,vec,observer,tdb,predict,ROOT
from season_fifth import refine,negative
from sky import elements
from pathlib import Path
import numpy as np,pandas as pd
def seeds(x,s,d):
    # Bound the memory for the grid by processing a block of reports at a time.
    cols=s[statecols].to_numpy()
    center=s.epoch.iloc[0]
    t=x.mjd.to_numpy()
    dt=tdb(t)-center
    obs=observer(t,'W84')
    truth=vec(x.ra,x.dec)
    results=[]
    for j in range(0,len(d),137):
        if (ROOT/'halt').exists():raise SystemExit
        r=d.iloc[j:j+137].copy()
        v=vec(r.ra,r.dec)
        h=tdb(r.mid.to_numpy())-center
        o=observer(r.mid.to_numpy(),'W84')
        gap=AS*norm(predict(cols,h,o)[0]-v)
        use=gap.min(axis=0)<230.
        m=use.sum()
        if not m:continue
        f=cols[gap.argmin(axis=0)[use]].copy()
        def add(a,b):
            return np.concatenate([np.broadcast_to(a,(m,)+a.shape),b[use,None]],axis=1)
        tx=add(dt,h);ox=add(obs,o);vx=add(truth,v)
        best,loss=refine(f,tx,ox,vx)
        idx=np.flatnonzero(use)
        z=r.iloc[idx].copy()
        z['rms']=loss
        z['r']=norm(best[:,:3])
        z['start']=gap.min(axis=0)[use]
        z[statecols]=best
        results.append(z)
    if results:return pd.concat(results).sort_values('rms')
    return pd.DataFrame()
def pairs(q,s,d,radius=12.):
    good=q[q.rms<.32].reset_index(drop=True)
    frames=[]
    # Work one physical night at a time and interpolate positions between two bracketing times.
    if not len(good):return pd.DataFrame()
    from scipy.spatial import cKDTree
    for n,b in d.groupby('night'):
        a=good[good.night!=n]
        if not len(a):continue
        vals=vec(b.ra,b.dec)
        t=b.mid.to_numpy()
        epochs=np.array([min(t)-.001,max(t)+.001])
        u=predict(a[statecols].to_numpy(),tdb(epochs)-s.epoch.iloc[0],observer(epochs,'W84'))[0]
        tree=cKDTree(vals)
        hits=tree.query_ball_point(np.mean(u,axis=1),.5*norm(u[:,1]-u[:,0])+(radius+4.)/AS)
        ii=np.repeat(np.arange(len(a)),list(map(len,hits)))
        if not len(ii):continue
        jj=np.concatenate(hits).astype(int)
        f=(t[jj]-epochs[0])/np.ptp(epochs)
        gap=AS*norm(vals[jj]-(u[ii,0]+f[:,None]*(u[ii,1]-u[ii,0])))
        for k in np.flatnonzero(gap<radius):
            h=a.iloc[ii[k]];r=b.iloc[jj[k]]
            frames.append(dict(seed=h.id,other=r.id,dt=r.mid-h.mid,gap=gap[k],r=h.r,rms=h.rms,V=h.V,V2=r.V))
    if frames:return pd.DataFrame(frames).sort_values('gap')
    return pd.DataFrame()
def run(p):
    d=prepare(p)
    s=pd.read_csv(p/'family.csv')
    x=pd.read_csv(p/'motion.csv')
    print('from',p.name,'anchors',len(x),'family',len(s),'entries',len(d),flush=True)
    f=p/'bridge.csv.gz'
    if f.exists():
        old=pd.read_csv(f)
        d0=d[~d.id.isin(old.id)]
        q=pd.concat([old,seeds(x,s,d0)],ignore_index=True)
    else:q=seeds(x,s,d)
    if not len(q):return
    q.to_csv(f,index=False)
    print('tried',len(q),'pass',sum(q.rms<.32),'rms',q.rms.min(),flush=True)
    r=pairs(q,s,d)
    if len(r):
        r.to_csv(p/'repeats.csv',index=False)
        print('pairs',len(r),r.head(10).round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    run(ROOT/'angular'/'single'/'stitch'/'117812_12300'/'long')
