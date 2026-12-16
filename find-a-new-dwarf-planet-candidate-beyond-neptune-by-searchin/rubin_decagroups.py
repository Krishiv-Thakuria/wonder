"""Combine repeated pairs that trace a single moving track. Retain membership for validation."""
from rubin_decaquiet import *
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sky import unit,lonlat
def solve(d):
    t=d.utc.to_numpy()
    x=vec(d.ra,d.dec)
    center=unit(x.mean(axis=0))
    axes=basis(center)[:2]
    xy=AS*(x-center)@axes.T
    e=d.sig.to_numpy()
    use=np.ones(len(d),bool)
    for turn in range(12):
        if sum(use)<2:return
        mid=np.average(t[use],weights=1/e[use]**2)
        dt=(t-mid)*24
        dt2=(dt[use]**2/e[use]**2).sum()
        if dt2<1.:return
        off=np.average(xy[use],axis=0,weights=1/e[use]**2)
        v=((xy[use]/e[use,None]**2)*dt[use,None]).sum(axis=0)/dt2
        dz=norm(xy-off-v*dt[:,None])
        take=dz<np.hypot(3*e,.088)
        if np.array_equal(take,use):break
        use=take
    else:return
    y=d[use]
    span=np.ptp(dt[use])
    if span<.17 or not y.mjd.is_unique:return
    sig=np.hypot(1/np.sqrt(dt2),.023)
    ra,dec=lonlat(unit(center+off@axes/AS))
    return dict(mjd=mid,ra=ra,dec=dec,vx=v[0],vy=v[1],span=span,err=sig,sig=norm(v)/sig,V=y.V.median(),
                dV=np.ptp(y.V.to_numpy()),sn=y.snr.median(),rel=y.reliability.fillna(.5).median(),rms=np.sqrt(np.mean(dz[use]**2)),
                n=len(y),total=len(d),keys=' '.join(map(str,y.index)),other=y.near.max())
def combine(q,x):
    keys,idx=np.unique(q[['i','j']].to_numpy(),return_inverse=True)
    a=coo_matrix((np.ones(len(idx)),(idx[:,0],idx[:,1])),shape=(len(keys),len(keys)))
    count,label=connected_components(a,directed=False)
    print('nodes',len(keys),'components',count,'sizes',np.bincount(label).max(),flush=True)
    times=x.loc[keys].assign(label=label).sort_values('utc')
    rows=[]
    for i,g in times.groupby('label'):
        if stop():raise SystemExit
        p=solve(g)
        if p is not None:rows.append(dict(cluster=i,**p))
    a=pd.DataFrame(rows)
    t=a.mjd.to_numpy()
    u=vec(a.ra,a.dec)
    z=observer(t+.002,'X05')-observer(t-.002,'X05')
    base=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],z)/.096
    loss=np.full(len(a),1.e6)
    r0=loss.copy()
    for r in np.geomspace(26,500,300):
        e=(norm(a[['vx','vy']].to_numpy()+base/r)-.0249*AS/(24*r**1.5))/a.err.to_numpy()
        r0=np.where(e<loss,r,r0)
        loss=np.minimum(e,loss)
    return a.assign(speederr=loss,r0=r0,H=a.V-10*np.log10(r0))

def run():
    x=pd.read_csv(out/'exposures.csv.gz').set_index('key').join(pd.read_csv(out/'repeats.csv.gz').set_index('key'))
    q=pd.read_csv(out/'quiet.csv.gz')
    a=combine(q,x)
    a.to_csv(out/'clusters.csv.gz',index=False)
    print(a.groupby([a.n.clip(upper=5),a.speederr<2]).size())
    cols=['cluster','n','mjd','ra','dec','V','span','sig','vx','vy','speederr','H']
    print(a.nlargest(10,'n')[cols].round(3).to_string(index=False))
if __name__=='__main__':run()
