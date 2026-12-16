"""Hold barycentric line-of-sight position and velocity fixed, optimize the other four coordinates."""
from canfind_cones import *
from decam_colortest import timed
from season_fifth import negative,predict
from sky import tdb,SYSTEM,AS,unit,C,elements,lonlat
pairs=[[47561,49810],[403487,403486],[152374,152376],[155607,155606],[198105,198106],[225764,225765]]
statecols=['x','y','z','vx','vy','vz']
def measurements(w,ex):
    d=pd.read_csv(w/'targets.csv')
    a=near(d,pd.read_csv(w/'objects.csv.gz'))
    z=pd.read_csv(w/'measure.csv.gz').merge(a[['id','res','track']],left_on='objectid',right_on='id')
    z=z[z.exposure.isin(ex.exposure)]
    return timed(z,ex)
def profile(x,nr=430,nv=31,site='W84',bounds=(27.,245.)):
    u=vec(x.ra,x.dec)
    t=tdb(x.mjd.to_numpy())
    o=observer(x.mjd.to_numpy(),site)
    axes=basis(unit(u.mean(axis=0)))
    epoch=t.mean()
    v=u@axes.T
    p=o@axes.T
    w=x.sig.to_numpy()**-2
    z=1./np.linspace(1./bounds[0],1./bounds[1],nr)
    vs=np.linspace(-.987,.987,nv)
    speed=np.sqrt(2.*SYSTEM/z)[:,None]*vs
    zz=np.repeat(z,nv)
    vz=speed.ravel()
    lag=t-epoch-zz[:,None]/C
    dist=(zz[:,None]+vz[:,None]*lag-p[:,2])/v[:,2]
    lag=t-epoch-dist/C
    d=(zz[:,None]+vz[:,None]*lag-p[:,2])/v[:,2]
    y=p[None,:,:2]+v[None,:,:2]*d[:,:,None]
    design=np.stack([np.ones_like(lag),lag],axis=2)
    wt=design.swapaxes(1,2)*w
    lin=np.linalg.solve(wt@design,wt)
    fit=lin@y
    fixed=np.c_[zz,vz]
    s=np.concatenate([fit,fixed[:,:,None]],axis=2)@axes
    s=s.reshape(-1,6)
    ok=negative(s)
    s=s[ok]
    if not len(s):return pd.DataFrame()
    lin=lin[ok]
    for j in range(4):
        q,rg,l=predict(s,t-epoch,o)
        dr=(u-q)@axes.T
        if j==3:break
        change=lin@(dr[:,:,:2]*rg[:,:,None])
        s+=(change@axes[:2]).reshape(-1,6)
        keep=negative(s)
        s=s[keep]
        lin=lin[keep]
        if not len(s):return pd.DataFrame()
    miss=AS*norm(dr)
    chi=(miss**2)@w
    table=pd.DataFrame(s,columns=statecols)
    table['chi']=chi
    table['delta']=chi-chi.min()
    table['r']=norm(s[:,:3])
    table['rho']=rg.mean(axis=1)
    table['rms']=np.sqrt((miss**2).mean(axis=1))
    table['max']=miss.max(axis=1)
    table['H']=x.V.median()-5*np.log10(table.r*table.rho)
    table['epoch']=epoch
    return table.sort_values('chi').reset_index(drop=True)
def report(m,dest=None):
    for a,b in pairs:
        x=m[m.track.isin([a,b])].drop_duplicates('measid')
        f=profile(x)
        print(a,b,len(x),'days',round(np.ptp(x.mjd.to_numpy()),3),'bound',len(f),flush=True)
        if not len(f):continue
        y=f[f.delta<9]
        print('best',f.iloc[0][['chi','r','rho','H','rms','max']].round(3).to_dict(),'dchi<9',np.round([y.r.min(),y.r.max(),y.H.min(),y.H.max()],3),flush=True)
        row=f.iloc[0]
        g=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=row.epoch)
        pred=g.evaluate(row[statecols].to_numpy(float),g.t,g.obs)[0]
        print('gravity check',np.round(AS*norm(pred-g.v),3),flush=True)
        if dest is not None:y.to_csv(dest/f'profile-{a}.csv.gz',index=False)
if __name__=='__main__':
    m=measurements(folder/'cones-0',all_visits())
    report(m,folder)
