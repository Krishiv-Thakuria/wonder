"""Project short track families across field boundaries and test other-season directions and rates."""
from decam_angulargraph import *
from decam_longstay import area as stares
from canfind_profile import profile,statecols
from sky import unit,lonlat,tdb,drift,C,AS,vec,norm,basis
from season_fifth import refine,negative
from scipy.interpolate import CubicSpline
from scipy.stats import chi2
import time,json
out=ROOT/'transfer'/'corrected'
def stop():return (ROOT/'halt').exists() or (out/'stop').exists()
def catalog():
    out.mkdir(exist_ok=True,parents=True)
    p=out/'pool.csv.gz'
    if p.exists():return pd.read_csv(p)
    parts=[]
    for f in sorted(work.glob('1???/rates.csv.gz')):
        b=normal(pd.read_csv(f)).copy()
        parts.append(b.assign(region=f.parent.name))
    for f in sorted(stares.glob('*/checked.csv')):
        q=pd.read_csv(f)
        parts.append(q.assign(ndet=q.n,region='s'+f.parent.name))
    fields=['id','ra','dec','mjd','V','sig','err','vx','vy','span','ndet','region']
    d=pd.concat([a[fields] for a in parts],ignore_index=True)
    d=d.drop_duplicates('id',keep='last').sort_values('mjd').reset_index(drop=True)
    d.to_csv(p,index=False)
    return d
def arcs():
    path=out/'arcs.csv'
    if path.exists():return pd.read_csv(path)
    rows=[]
    for f in sorted(work.glob('1???/checks.csv')):
        w=f.parent
        a=pd.read_csv(f)
        h=a[(a.known.notna())&(a.near>1.5)&(a.hmin<5.95)&(a.rms<.26)&(a.dV<1.13)]
        for u in h.itertuples():rows.append(dict(region=int(w.name),ids=' '.join(sorted([u.first,u.second])),n=u.n,span=u.days,hmin=u.hmin,rms=u.rms,dV=u.dV,near=u.near))
        if not (w/'groups.csv').exists():continue
        a=pd.read_csv(w/'groups.csv')
        for u in a[(a.matched==0)&(a.hmin<6.16)&(a.rms<.26)&(a.dV<1.25)].itertuples():
            rows.append(dict(region=int(w.name),ids=' '.join(sorted(u.ids.split())),n=u.n,span=u.days,hmin=u.hmin,rms=u.rms,dV=u.dV,near=u.near))
    q=pd.DataFrame(rows).drop_duplicates('ids')
    q['priority']=np.log(q.n)+np.log1p(q.span)*.30-q.dV*.38-q.rms-.24*q.hmin
    q=q.sort_values(['priority','ids'],ascending=[False,True]).reset_index(drop=True)
    q.to_csv(path,index=False)
    return q

class Footprint:
    def __init__(self,d):
        self.d=d
        self.sky=vec(d.ra,d.dec)
        self.tree=cKDTree(self.sky)
        self.time=tdb(d.mjd.to_numpy())
        self.obs=observer(d.mjd.to_numpy(),'W84')
        self.mag=d.V.to_numpy()
    def candidates(self,x,s):
        # Interpolate the slowly changing positions of bodies, not apparent sky directions.
        t=s.epoch.iat[0]
        states=s[statecols].to_numpy()
        j=np.array(self.tree.query_ball_point(vec(x.ra.mean(),x.dec.mean()),.57),dtype=int)
        gap=abs(self.time[j]-t)
        use=(gap>116.)&(abs(self.mag[j]-x.V.median())<1.18)
        j=j[use]
        if not len(j):return
        grid=np.arange(self.time[j].min()-75,self.time[j].max()+150.,75.)
        body=drift(states[None],(grid-t)[:,None]-norm(states[:,:3])[None]/C)
        at=CubicSpline(grid,body,axis=0)
        # Coarse rejection with a sphere enclosing the observer locations in each window.
        order=np.argsort(self.time[j]);j=j[order]
        k=np.unique((self.time[j]/38.).astype(int),return_index=True)[1]
        ids=[];best=[];gaps=[]
        for block in np.split(j,k[1:]):
            times=self.time[block]
            center=times.mean()
            b=at(center)
            mid=self.obs[block].mean(axis=0)
            radius=(norm(self.obs[block]-mid).max()+.007*np.max(abs(times-center)))/norm(b-mid).min()+.004
            miss=cKDTree(unit(b-mid)).query(self.sky[block])[0]
            passed=block[miss<radius]
            for ids0 in range(0,len(passed),84):
                ii=passed[ids0:ids0+84]
                u=unit(at(self.time[ii])-self.obs[ii,None])
                err=AS*norm(u-self.sky[ii,None])
                take=err.min(axis=1)<340.
                if not take.any():continue
                ids.extend(ii[take]);best.extend(err[take].argmin(axis=1));gaps.extend(err[take].min(axis=1))
        if not ids:return
        a=self.d.iloc[ids].copy()
        a['start']=gaps
        a['model']=best
        return a
    def update(self,x,s,a):
        t=s.epoch.iat[0]
        h=x.mjd.to_numpy()
        o=observer(h,'W84')
        dt=tdb(h)-t
        sky=vec(x.ra,x.dec)
        out=[]
        for i in range(0,len(a),110):
            b=a.iloc[i:i+110].copy()
            j=b.index.to_numpy()
            def add(y,z):return np.concatenate([np.broadcast_to(y,(len(b),)+y.shape),z[j,None]],axis=1)
            ts=add(dt,self.time-t)
            obs=add(o,self.obs)
            truth=add(sky,self.sky)
            initial=s[statecols].to_numpy()[b.model]
            sol,err=refine(initial,ts,obs,truth)
            use=(err<.33)&negative(sol)
            if not use.any():continue
            y=b[use].rename(columns={'vx':'east','vy':'north'}).copy()
            sol=sol[use]
            y[statecols]=sol
            y['rms']=err[use]
            y['epoch']=t
            y['r']=norm(sol[:,:3])
            y['H']=x.V.median()-5*np.log10(y.r*norm(sol[:,:3]-o.mean(axis=0)))
            delta=tdb(y.mjd.to_numpy())-t
            time=y.mjd.to_numpy()
            from season_fifth import predict
            def position(dh):
                return predict(sol,delta[:,None]+dh,observer(time+dh,'W84')[:,None,:])[0][:,0]
            A=AS*(position(.002)-position(-.002))/(24*.004)
            motion=np.einsum('nij,nj->ni',basis(self.sky[y.index])[:,:2],A)
            y['vpred'],y['wpred']=motion.T
            y['mismatch']=norm(motion-y[['east','north']].to_numpy())/np.hypot(.055,y.err)
            y['dv']=abs(y.V-x.V.median())
            out.append(y[y.mismatch<3.6])
        if out:return pd.concat(out).sort_values('rms')
def run():
    d=catalog()
    b=arcs()
    print('pool',len(d),'arcs',len(b),flush=True)
    m=Footprint(d)
    ex=all_visits()
    cached={}
    for i,r in b.iterrows():
        if stop():break
        p=out/str(i)
        if (p/'stats.json').exists():continue
        p.mkdir(exist_ok=True)
        if r.region not in cached:cached[r.region]=points(work/str(r.region),ex)
        z=cached[r.region]
        x=z[z.objectid.isin(r.ids.split())].sort_values('mjd')
        assert len(x)==r.n and x.expnum.is_unique
        t0=time.monotonic()
        a=profile(x,nr=490,nv=25)
        if len(a):
            a=a[(a.delta<12.)&(a.H<6.56)]
            s=a.iloc[np.linspace(0,len(a)-1,min(len(a),695),dtype=int)]
        else:s=a
        stats=dict(i=i,region=int(r.region),n=len(x),states=len(s),near=0,keep=0)
        q=m.candidates(x,s) if len(s) else None
        if q is not None and len(q):
            stats['near']=len(q)
            t=m.update(x,s,q)
            if t is not None and len(t):
                stats['keep']=len(t)
                x.to_csv(p/'arc.csv',index=False)
                t.to_csv(p/'other.csv',index=False)
                print(i,r.ids,'admitted',len(t),'strong',sum(t.sig>3.2),'lowest H',round(t.H.min(),3),flush=True)
        stats['seconds']=time.monotonic()-t0
        (p/'stats.json').write_text(json.dumps(stats)+'\n')
        if i%20==0:print(stats,flush=True)
if __name__=='__main__':run()
