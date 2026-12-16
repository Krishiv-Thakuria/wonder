"""Look for distant and historical reports along a family of admissible arcs."""
from canfind_solve import *
from sky import rows,earth
from scipy.interpolate import CubicSpline
def corridor(s,lo,hi):
    # Use the whole bounding rectangle as a prefilter, then evaluate each surviving measurement.
    times=np.arange(lo-4.,hi+8.,4.)
    center=s.epoch.iloc[0]
    paths=[]
    for k in range(0,len(s),42):
        z=s.iloc[k:k+42][statecols].to_numpy()
        u=predict(z,times-center,earth(times))[0]
        paths.append(np.stack([u.min(axis=0),u.max(axis=0)]))
    lower=CubicSpline(times,np.min([r[0] for r in paths],axis=0))
    upper=CubicSpline(times,np.max([r[1] for r in paths],axis=0))
    return lower,upper
def prior(s,lo=50500.,hi=61450.):
    low,high=corridor(s,lo,hi)
    out=[]
    source=rows()
    for k in range(0,len(source),120000):
        a=source[k:k+120000]
        a=a[(a['mjd']>lo)&(a['mjd']<hi)]
        v=vec(a['ra'],a['dec'])
        t=a['mjd']
        ix=(v>=low(t)-80./AS).all(axis=1)&(v<=high(t)+80./AS).all(axis=1)
        if not ix.any():continue
        y=a[ix]
        for j in range(0,len(y),400):
            d=y[j:j+400]
            obs=observer(d['mjd'],d['code'])
            u=predict(s[statecols].to_numpy(),tdb(d['mjd'])-s.epoch.iloc[0],obs)[0]
            dist=AS*norm(u-vec(d['ra'],d['dec']))
            for h in np.flatnonzero(dist.min(axis=0)<160.):
                r=d[h]
                out.append(dict(mjd=r['mjd'],ra=r['ra'],dec=r['dec'],code=r['code'].decode(),name=r['name'].decode(),mag=r['mag'],sep=dist[:,h].min(),model=dist[:,h].argmin()))
    d=pd.DataFrame(out)
    if len(d):
        print('prior',len(d),d.name.nunique(),flush=True)
        print(d.groupby(['name','code']).agg({'sep':['min','max','size'],'mjd':'min'}).sort_values(('sep','min')).head(22).round(3).to_string(),flush=True)
    return d
def dates(s,ex):
    t=ex.mjd.to_numpy()+ex.exptime.to_numpy()/172800.
    f=Fit(t[:1],'W84',[0.],[0.],.1,epoch=s.epoch.iloc[0],limits=(55000.,61000.))
    f.state=s.iloc[0][statecols].to_numpy(float)
    at=f.g.integrate(f.state,f.epoch,t.min()-4,t.max()+1)
    o=observer(t,'W84',True)
    u=at(tdb(t))[:,:3]-o
    for j in range(3):u=at(tdb(t)-norm(u)/C)[:,:3]-o
    miss=AS*norm(unit(u)-vec(ex.ra,ex.dec))
    dt=t-f.epoch
    z=ex[(abs(dt)>125.)&(miss<3600.+abs(dt)*8.)].copy()
    t=z.mjd.to_numpy()+z.exptime.to_numpy()/172800.
    u=predict(s[statecols].to_numpy(),tdb(t)-f.epoch,observer(t,'W84'))[0]
    sep=AS*norm(u-vec(z.ra,z.dec))
    q=z.assign(night=(t-.6).astype(int),frac=(sep<3550.).mean(axis=0),gap=sep.min(axis=0)/3600.)
    q=q[q.gap<1.08].copy()
    print('other visits',len(q),'nights',q.night.nunique(),flush=True)
    print(q.groupby('night').agg({'frac':'max','gap':'min','depth95':'max','expnum':'count'}).head(20).round(3).to_string())
    return q
if __name__=='__main__':
    ex=all_visits()
    m=measurements(folder/'cones-0',ex)
    w=folder/'extra-47561'
    x,y,f=follow(47561,49810,m,ex,w,False)
    s=y[y.delta<9]
    print('count',len(s),flush=True)
    s.to_csv(w/'family.csv',index=False)
    x.to_csv(w/'motion.csv',index=False)
    dates(s,ex).to_csv(w/'visits.csv',index=False)
    prior(s).to_csv(w/'itf.csv',index=False)
