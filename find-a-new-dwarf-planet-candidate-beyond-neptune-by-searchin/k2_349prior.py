"""Screen both catalog orbits and unlinked positions for the K2 polar-orbit hypothesis."""
from k2_349 import *
from k2_epochprior import prior,screen
from known import intersections
from sky import tdb,observer
from south_fifth import all_visits
def compare(save=False):
    p=nominal()
    r=p.iloc[0]
    t=np.array([57566.53689390709])
    u=positions(p,spline(),t)[0,0]
    known=pd.read_csv(prior/'comparison.csv.gz',dtype={'designation':str})
    known['sep']=norm(vec(known.ra,known.dec)-u)*AS
    print(len(known),'middle epoch',lonlat(u),flush=True)
    print(known.nsmallest(5,'sep')[['designation','ra','dec','sep']].round(5).to_string(index=False),flush=True)
    q=pd.read_csv(prior/'near-days.csv.gz',dtype={'designation':str})
    grid=pd.read_csv(deep/'range-grid.csv.gz')
    grid=grid[grid.trial==349].reset_index(drop=True)
    true=vec(q.ra,q.dec)
    # Compare at the catalog endpoints using the full original zero-radial-speed
    # grid for this trial. Retain both the frozen path and nearest template.
    days,k=np.unique(q.utc,return_inverse=True)
    out=np.empty(len(k));pos=out.copy()
    for i in range(0,len(days),80):
        if stop():raise SystemExit
        time=days[i:i+80]
        tau=tdb(time)
        o=observer(time,'500')
        v=predict(grid[cols].to_numpy(),tau[None]-grid.epoch.to_numpy()[:,None],o)[0]
        ind=np.flatnonzero((k>=i)&(k<i+len(time)))
        gap=norm(v[:,k[ind]-i,:]-true[ind])*AS
        out[ind]=gap.min(axis=0)
        pos[ind]=gap[int(r.path)]
    q['near']=out;q['fixed']=pos
    print('days',len(q),'epoch neighbors',flush=True)
    show=['catalog','designation','endpoint','date','near','fixed']
    for col in ['near','fixed']:print(q.nsmallest(5,col)[show].round(2).to_string(index=False),flush=True)
    a=intersections(r[cols].to_numpy(float),r.epoch)
    print('ITF',len(a),a.head(8).to_string(index=False),flush=True)
    if save:
        out=target/'prior'
        out.mkdir(exist_ok=True)
        known.nsmallest(50,'sep')[['catalog','designation','ra','dec','sep']].to_csv(out/'nominal.csv',index=False)
        pd.concat([q.nsmallest(40,col) for col in ['near','fixed']])[show].drop_duplicates().to_csv(out/'dates.csv',index=False)
        a.to_csv(out/'intersections.csv',index=False)
def visits_w84():
    from orbit import Gravity
    from sky import C
    a=all_visits()
    a=a[(a.mjd>56000)&(a.mjd<62000)&(a.dec.between(-49.,-8.))&(a.ra.between(240.,305.))].copy()
    z=nominal().iloc[0]
    g=Gravity(55000.,62200.)
    f=g.integrate(z[cols].to_numpy(float),z.epoch,55980.,62000.)
    utc=a.mjd.to_numpy()+a.exptime.to_numpy()/172800.
    t=tdb(utc);o=observer(utc,'W84')
    v=f(t)[:,:3]-o
    for _ in range(3):v=f(t-norm(v)/C)[:,:3]-o
    a['sep']=AS*norm(unit(v)-vec(a.ra,a.dec))/3600.
    a['pra'],a['pdec']=lonlat(v)
    near=a[a.sep<1.05].sort_values('mjd')
    print('W84 nearby exposures',len(near),'max depth',near.depth95.max(),flush=True)
    near.to_csv(deep/'w84-349.csv',index=False)
    print(near.nlargest(9,'depth95')[['expnum','mjd','exptime','filter','depth95','fwhm','sep','pra','pdec']].round(4).to_string(index=False))
if __name__=='__main__':
    if '--w84' in sys.argv:visits_w84()
    else:compare('--save' in sys.argv)
