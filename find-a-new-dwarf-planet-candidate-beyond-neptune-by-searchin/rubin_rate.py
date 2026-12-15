"""Measure short Rubin arcs directly from the constituent DIA detections."""
from rubin_groups import *
from sky import unit,SYSTEM
from known import Catalog


def measure(obs):
    d=obs.drop_duplicates('measurement_id').sort_values(['oid','utc']).reset_index(drop=True)
    # Use a separate track fit for each assigned object. Reject same-exposure pairs.
    a=d.groupby('oid',sort=False)
    i=a.ngroup().values
    n=a.size().values
    m=len(n)
    k=np.cumsum(n)-n
    def avg(x):
        return np.bincount(i,weights=x,minlength=m)/n
    t=d.utc.values
    hours=24*(t[k+n-1]-t[k])
    dt=(t-avg(t)[i])*24.
    wt=avg(dt*dt)
    ra0=d.ra.values[k][i]
    ra=(avg(ra0+(d.ra.values-ra0+180.)%360.-180.))%360.
    dec=avg(d.dec)
    u=vec(ra,dec)
    b=basis(u)[:,:2]
    def project(v):
        return np.einsum('nij,nj->ni',b[i],v)*AS
    def rate(x):
        return avg(x*dt)/wt
    xy=project(vec(d.ra,d.dec)-u[i])
    vx,vy=map(rate,xy.T)
    err=norm(xy-np.column_stack([vx[i],vy[i]])*dt[:,None])
    rms=np.sqrt(avg(err*err))
    o=observer(t,'X05',True)
    ref=-project(o-o[k][i])
    rx,ry=map(rate,ref.T)
    # Conservative allowance for centroid error, in arcsec per axis.
    per=np.sqrt((3600*d.decerr.values)**2+(3600*d.raerr.values*np.cos(np.deg2rad(d.dec)))**2)/np.sqrt(2.)
    e=np.maximum(np.maximum(.06,avg(per)),rms/np.sqrt(2.))
    lever=np.sqrt(wt*n)
    z=pd.DataFrame(dict(name=d.oid.values[k].astype(str),code='X05',n=n,mjd=avg(t),ra=ra,dec=dec,mag=avg(d.V),
        hours=hours,rms=rms,vx=vx,vy=vy,lever=lever,speed=np.hypot(vx,vy),err=e/lever,
        refx=rx,refy=ry,rel=avg(d.reliability.fillna(0)),template=avg(abs(d.templateflux.fillna(0)/d.psfflux)),
        visits=a.visit.nunique().values))
    z['signif']=z.speed/z.err
    r=np.geomspace(27.,500.,260)
    mis=np.hypot(vx[:,None]-rx[:,None]/r,vy[:,None]-ry[:,None]/r)
    allowed=mis<np.sqrt(2*SYSTEM/r)*AS/24/r+3.25*z.err.values[:,None]+.035
    z['best']=r[np.where(allowed,mis,np.inf).argmin(axis=1)]
    z['rmin']=np.where(allowed,r,np.inf).min(axis=1)
    z['rmax']=np.where(allowed,r,0).max(axis=1)
    z['Hproxy']=z.mag-10*np.log10(z.best)
    z['eligible']=(z.visits==z.n)&(z.rms<.21)&(z.rmin<=z.rmax)&(z.speed<7)&(z.template<1.1)&(z.rel>.20)
    return z


def survey(m,look=True):
    paths=sorted(base.glob('group-???.csv'))[:m]
    tabs=[pd.read_csv(p).assign(tile=int(p.stem[-3:])) for p in paths]
    valid=[q for q in tabs if len(q)]
    if not valid:return
    d=pd.concat(valid,ignore_index=True).drop_duplicates('measurement_id')
    d['oid']=d.oid.astype('int64')
    d['measurement_id']=d.measurement_id.astype('int64')
    x=measure(d)
    z=x[x.eligible&(x.signif>=2.5)].sort_values('signif',ascending=False).copy()
    print('fields',len(paths),'positions',len(d),'groups',len(x),'eligible',sum(x.eligible),'motion',len(z),'H<6.5',sum(z.Hproxy<6.5),flush=True)
    if len(z) and look:
        cat=Catalog()
        z[['nearest','sep']]=[cat.near(q.mjd,q.code,q.ra,q.dec,1)[0] for q in z.itertuples()]
        print(z.head(15)[['name','n','hours','mjd','ra','dec','mag','speed','err','rel','best','Hproxy','nearest','sep']].round(3).to_string(index=False),flush=True)
        print('within 10',sum(z.sep<10),'unmatched if H<6',sum((z.sep>60)&(z.Hproxy<6)),flush=True)
    return x,z,d


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=200)
    a=p.parse_args()
    x,z,d=survey(a.first)
    x.to_csv(base/'motion.csv',index=False)
    z.to_csv(base/'selected.csv',index=False)
