"""Estimate approximate centroids from the August stacks, then fit a distance family."""
from decam_endpointstack import *
from decam_slowbound import constrained
from orbit import Fit
from sky import elements
def center(w,s,y,loc):
    grid=np.mgrid[-20:21,-20:21].reshape(2,-1).T*.035
    data=samples(s,y,loc,grid)
    t=y.mid.to_numpy()
    v=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0][0]
    labels=np.searchsorted([891100,891300,891500,891700,891866,891874,891909],y.expnum)
    rows=[]
    for k in np.unique(labels):
        ii=np.flatnonzero(labels==k)
        q=np.clip(data[ii,0],-5,8).mean(axis=0)
        m=np.nanargmax(q)
        off=grid[m]
        shift=norm(off)
        shape=y.iloc[ii].fwhm.median()
        sig=np.hypot(.095,.7*shape/max(.5,q[m]*np.sqrt(len(ii))))
        t0=t[ii].mean()
        loc0=predict(s[statecols].to_numpy(),tdb(np.array([t0]))-s.epoch.iloc[0],observer(np.array([t0]),'W84'))[0][0,0]
        u=unit(loc0+off@basis(loc0)[:2]/AS)
        ra,dec=lonlat(u)
        rows.append(dict(mjd=t0,ra=ra,dec=dec,n=len(ii),sig=sig,peak=q[m],coarse=q[len(grid)//2],
            V=24.12,dx=off[0],dy=off[1],shift=shift,exposures=' '.join(map(str,y.expnum.iloc[ii]))))
    return pd.DataFrame(rows)
def arc(w,dest=None):
    s=paths(w)
    y,l=setpaths(w)
    y=y[y.night<=58724].copy()
    a=center(w,s.iloc[[2]],y,l)
    print(a.round(5).to_string(index=False),flush=True)
    z=a[(a.peak>1.75)&(a['shift']<.61)].copy()
    b=pd.read_csv(w/'motion.csv').iloc[:11][['mjd','ra','dec','V','sig']].copy()
    b['sig']=np.hypot(b.sig,.09)
    for x in [z,pd.concat([z,b],ignore_index=True).sort_values('mjd')]:
        q=constrained(x,28.,110.,420,19)
        p=q[q.delta<9]
        print('input',len(x),'best',p.iloc[0][['chi','rms','r','H']].round(4).to_dict(),'range',p.r.min(),p.r.max(),flush=True)
        for dt in [-350.,29.,365.,730.]:
            ts=np.array([58725.28+dt])
            u=predict(p[statecols].to_numpy(),tdb(ts)-p.epoch.iloc[0],observer(ts,'W84'))[0][:,0]
            ctr=unit(u.mean(axis=0))
            print(dt,np.round(lonlat(ctr),6),'spread',round(max(norm(u-ctr)*AS),2))
    if dest:
        dest.mkdir(exist_ok=True)
        x.to_csv(dest/'motion.csv',index=False)
        s=p.iloc[np.linspace(0,len(p)-1,min(605,len(p)),dtype=int)]
        s.to_csv(dest/'family.csv',index=False)
    return x,p
if __name__=='__main__':
    w=area/'4'/'106231_13010'/'broad'
    arc(w,w/'astrometry')
