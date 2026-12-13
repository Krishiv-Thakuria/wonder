"""Causal predictors at each usable forecast origin. Coordinates stay local."""
import numpy as np
import pandas as pd
from tracks import DAY, HOUR, clip, dot, unit, displacement, windows, series

LAGS=2.**np.arange(1,9)

def features(tr, *, stride=1, gap=0, tolerance=.20, extra=False, hmm=False):
    t,x=tr.time,tr.xy
    h,f,i,dt=windows(tr,stride=stride,gap=gap,tolerance=tolerance)
    n0=len(t)//3
    # Normalization independent of forecast outcomes, including in the gap test.
    # Estimate on pairs one nominal interval apart in the calibration prefix.
    ii=np.arange(n0)
    jj=tr.nearest(t[ii]-dt)
    good=abs(t[ii]-t[jj]-dt)<=tolerance*dt
    ii,jj=ii[good],jj[good]
    if len(ii)<30:
        return
    lengths=abs(displacement(x[ii],x[jj]))
    scale=np.median(lengths)
    if scale<=0:
        return
    prev=tr.nearest(t[jj]-dt)
    ok=abs(t[jj]-t[prev]-dt)<=tolerance*dt
    if ok.sum()<20:
        return
    crw=dot(unit(-displacement(x[jj[ok]],x[prev[ok]])),
            unit(displacement(x[jj[ok]],x[ii[ok]]))).mean()
    use=h[:,0]>=n0
    if use.sum()<30:
        return
    h,f,i=h[use],f[use],i[use]
    past=-displacement(x[h[:,1:]],x[h[:,:-1]])
    d=abs(past)
    w,v,u=unit(past).T
    speed=(d-scale)/(d+scale)
    y0=displacement(x[f[:,0]],x[f[:,1]])
    y=unit(y0)
    res=dict(study=tr.meta['id'],animal=tr.animal,cluster=tr.meta['cluster'],
             species=tr.meta['species'],category=tr.meta['group'],i=i,
             y=y,u=u,v=v,w=w,c=dot(v,u),b=dot(w,v),z=speed[:,-1],zp=speed[:,-2],
             step=d[:,-1],small=d.min(axis=1),nextstep=abs(y0),scale=scale,dt=dt/HOUR,
             crw=crw,straight=abs(past.sum(axis=1))/np.maximum(d.sum(axis=1),1e-8))
    # The time-t tangent plane is used for every historical bearing.
    # Missing anchors include points before the start of tracking.
    def history(lags, tol):
        k=tr.nearest(t[i,None]-lags)
        age=t[i,None]-t[k]
        valid=(k<i[:,None])&(np.abs(age-lags)<=tol)
        rel=displacement(x[i,None],x[k])
        return np.where(valid,rel,0j)
    radial=history(dt*LAGS,.25*dt*LAGS)
    for j in range(len(LAGS)):
        res[f'r{j+1}']=radial[:,j]
    # Fixed reference centre from the calibration third, valid near dateline.
    lon,lat=x[:n0].T
    center=np.array([(np.cos(lat)*np.cos(lon)).mean(),(np.cos(lat)*np.sin(lon)).mean(),
                     np.sin(lat).mean()])
    home=np.array([np.arctan2(center[1],center[0]),np.arctan2(center[2],np.hypot(*center[:2]))])
    res['home']=displacement(x[i],home)
    # Alternate moving centres at fixed timescales using only already known fixes.
    for lag in (8,32,128):
        span=lag*dt
        left=np.searchsorted(t,t[i]-span)
        av=[]
        for coord in [np.cos(x[:,1])*np.cos(x[:,0]),np.cos(x[:,1])*np.sin(x[:,0]),np.sin(x[:,1])]:
            total=np.r_[0,coord.cumsum()]
            av.append((total[i]-total[left])/np.maximum(i-left,1))
        home=np.column_stack([np.arctan2(av[1],av[0]),np.arctan2(av[2],np.hypot(*av[:2]))])
        res[f'home{lag}']=np.where(i>left,displacement(x[i],home),0j)
    if extra:
        # Clock-time comparators and more densely sampled recency kernels.
        for k in [1,2,3,4,5,6,7]:
            lag=k*DAY
            for j in range(-3,4):
                if (lag-j*dt)>0:
                    res[f'd{k}_{j}']=history(np.array([lag-j*dt]),.55*dt)[:,0]
                else:
                    res[f'd{k}_{j}']=0j
        for j in range(1,8):
            lag=1.5*2**j*dt
            res[f'm{j}']=history(np.array([lag]),.25*lag)[:,0]
    if hmm:
        from states import predict
        res['hmm']=predict(tr,dt,tolerance,scale,i,gap)
    return pd.DataFrame(res)

def build(split,partial=False,**kwargs):
    from fetch import studies
    tables=[]
    for tr in series(split,allow_partial=partial):
        d=features(tr,**kwargs)
        if d is not None:
            tables.append(d)
    if not tables:
        raise ValueError('No eligible tracks')
    return pd.concat(tables,ignore_index=True)

def weights(df,level='cluster'):
    """Each track equal within table, each table equal within optional cluster."""
    w=1/df.groupby(['study','animal']).study.transform('size')
    w=w/w.groupby(df.study).transform('sum')
    if level=='cluster':
        w=w/w.groupby(df.cluster).transform('sum')
    return (w/w.sum()).to_numpy()

def matrix_fit(m,y,w,ridge=.0001):
    x=np.asarray(m)
    gram=(x.conj().T@(w[:,None]*x)).real
    rhs=(x.conj().T@(w*y)).real
    return np.linalg.solve(gram+ridge*np.eye(len(gram)),rhs)
