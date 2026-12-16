"""Scan unused Rubin nights along the full family of permitted trajectories."""
from rubin_decaprofile import *
from rubin_decafollow import Visits
from season_fifth import predict
from scipy.interpolate import CubicSpline

def scan(pool,r,s,x):
    t=s.epoch.iat[0]
    mid=np.array([k for _,_,k in pool.vectors])
    states=s[statecols].to_numpy()
    utc=pool.epochs[mid]
    vectors=predict(states,pool.times[mid]-t,pool.obs[mid])[0]
    possible=[]
    for j,(lo,hi,k) in enumerate(pool.vectors):
        if min(abs(utc[j]-x.mjd))<.7:continue
        u=vectors[:,j]
        center=unit(np.mean(u,axis=0))
        rad=norm(u-center).max()
        size=max(pool.t[hi-1]-utc[j],utc[j]-pool.t[lo])
        margin=10.*24*size+85.
        ids=pool.tree.query_ball_point(center,rad+margin/AS)
        ii=np.array([i for i in ids if lo<=i<hi and abs(pool.V[i]-r.V)<1.15],dtype=int)
        if len(ii):
            near=cKDTree(u).query(pool.xy[ii])[0]*AS
            possible.extend(ii[near<margin])
    if not possible:return
    ii=np.array(possible,dtype=int)
    k=pool.k[ii]
    best=np.full((len(ii),5),np.inf)
    choice=np.zeros_like(best,dtype=int)
    # At each exposure use the observatory's topocentric position.
    for a in range(0,len(ii),60):
        sl=slice(a,a+60)
        ind=np.unique(k[sl],return_inverse=True)
        u=predict(states,pool.times[ind[0]]-t,pool.obs[ind[0]])[0][:,ind[1]]
        q=pool.xy[ii[sl]]
        delta=AS*np.einsum('nij,knj->kni',basis(q)[:,:2],q-u)
        for j,shift in enumerate(offsets):
            gap=norm(delta-shift)
            best[sl,j]=gap.min(axis=0)
            choice[sl,j]=gap.argmin(axis=0)
    # Use a narrower radius for interpolations with smaller orbit grid spacing.
    distance=np.minimum(abs(pool.t[ii]-x.mjd.min()),abs(pool.t[ii]-x.mjd.max()))
    k,l=np.where(best<np.minimum(12.,1.5+.036*distance[:,None]))
    if not len(k):return
    d=pool.x.iloc[ii[k]].copy()
    d['trial']=r.trial
    d['control']=l
    d['sep']=best[k,l]
    d['model']=choice[k,l]
    d['gap']=distance[k]
    near=pool.tree.query_ball_point(pool.xy[ii[k]],.6/AS)
    d['repeat']=[sum(abs(pool.t[j]-t)>1.25) for j,t in zip(near,d.utc)]
    return d

def survey():
    t=pd.read_csv(w/'bounds.csv')
    a=pd.read_csv(w/'alerts.csv.gz')
    pool=Visits()
    y=[]
    for r in t[t.Hmin<7.25].itertuples():
        if stop():return
        x=a[a.cluster.isin([r.start,r.end])].copy()
        s=pd.read_csv(w/f'profile-{r.trial}.csv.gz')
        d=scan(pool,r,s,x)
        if d is None:continue
        y.append(d)
        e=d[(d.control==0)&(d['repeat']==0)]
        print(r.trial,len(d),len(e),round(e.sep.min(),3),round(e.gap.max(),1),flush=True)
        pd.concat(y,ignore_index=True).to_csv(w/'scan.csv.gz',index=False)

if __name__=='__main__':survey()
