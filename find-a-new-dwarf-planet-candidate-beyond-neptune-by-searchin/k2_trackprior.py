"""Compare motion at observed epochs, including raw astrometry for selected near passes."""
from k2_epochprior import *
from duplicate import archive
from orbit import Fit
from sky import observer,stations
from scipy.optimize import least_squares
targets=['2026 NA6','2022 LZ15','2022 LV13','2025 MM399','2026 NZ5','2025 MP394','2025 NY550','119068','2015 HV378','2025 ML398']

def fetch():
    for j,name in enumerate(targets):
        if stop():return
        try:
            a=archive(name)
        except requests.RequestException as e:
            print(name,type(e).__name__,flush=True)
            if getattr(e.response,'status_code',0) in [401,403,429]:return
        else:
            print(name,len(a),np.unique(a['code']),a['mjd'].min(),a['mjd'].max(),time.ctime(),flush=True)
        if j<len(targets)-1:time.sleep(50)
if __name__=='__main__' and '--fetch' in sys.argv:fetch()

def proxy():
    # Use two liberal trial directions for the K2 rate at the outer ends
    # of the six-day arc. These are constraints, not measured astrometry.
    z=pd.read_csv(lead/'paths.csv')
    t=epochs()[[0,2]]
    return t,spline()(t),positions(z,spline(),t)[4]

def joint(t,o,v,model,err=.6,return_fit=False):
    k,b,d=proxy()
    n=len(t)
    times=np.r_[k,t]
    z=pd.read_csv(lead/'family.csv.gz').iloc[model]
    radec=lonlat(np.r_[d,v])
    fit=Fit(times-.0008,'500',*radec,np.r_[1.5,1.5,np.full(n,err)],epoch=z.epoch)
    fit.t=times
    fit.obs=np.r_[b,o]
    fit.solve(z[cols].to_numpy(float))
    if return_fit:return fit
    u,_,rho=fit.evaluate(fit.state,fit.t,fit.obs)
    dist=AS*norm(u-fit.v)
    p=fit.state
    return dict(rho=rho[:2].mean(),energy=norm(p[3:])**2*norm(p[:3])/(2.*SYSTEM),
        space_rms=np.sqrt(np.mean(dist[:2]**2)),other_rms=np.sqrt(np.mean(dist[2:]**2)),
        space_max=dist[:2].max(),other_max=dist[2:].max(),chi2=fit.chi2)

def raw(name):
    a=archive(name)
    assert set(a['code'])<=set(stations())
    t=tdb(a['mjd']);o=observer(a['mjd'],a['code'])
    v=vec(a['ra'],a['dec'])
    z=pd.read_csv(lead/'family.csv.gz')
    u=predict(z[cols].to_numpy(),t[None]-z.epoch.to_numpy()[:,None],o)[0]
    e=norm(u-v)*AS
    model=np.argmin(np.mean(e*e,axis=1))
    dx=(u[model]-v)@basis(v.mean(axis=0))[:2].T*AS
    result=joint(t,o,v,model)
    return dict(designation=name,n=len(t),span=t.max()-t.min(),model=model,
          grid_min=e[model].min(),grid_max=e[model].max(),
          spread=norm(np.ptp(dx,axis=0)),**result)

def compare():
    x=pd.read_csv(prior/'near-days.csv.gz',dtype={'designation':str})
    y=pd.read_csv(prior/'comparison.csv.gz',dtype={'designation':str})
    j=download().set_index('pdes')
    d=x[(x.catalog=='SBDB')&(x.relative<=1.5)].sort_values('relative').drop_duplicates('designation')
    print('screen',len(d),flush=True)
    out=[]
    g=Gravity(min(43000.,x.utc.min()-50.),max(62000.,y.epoch.max()+1.))
    for k,row in enumerate(d.itertuples()):
        if stop():return
        name=row.designation
        if name=='134340':
            print('skip Pluto, already compared against DE440s',flush=True)
            continue
        ref=x[(x.catalog=='SBDB')&(x.designation==name)]
        r=y[(y.catalog=='SBDB')&(y.designation==name)].iloc[0]
        t=tdb(ref.utc.to_numpy())
        arc=float(j.loc[name].data_arc or 0.)
        if len(t)<2 or np.ptp(t)<1.:
            print('no second date',name,arc,flush=True)
            continue
        o=earth(t)
        v=sky_at(g,t,o,r[cols].to_numpy(float),r.epoch)
        # Compare the two directions on the nominal catalog orbit at
        # the ends of its arc with the two spacecraft directions.
        try:
            result=joint(t,o,v,row.model,err=1.)
            out.append(dict(designation=name,span=arc,model=row.model,**result))
            if k%10==0 or result['chi2']<60:print(k,name,round(result['chi2'],2),time.ctime(),flush=True)
        except (ValueError,np.linalg.LinAlgError):print('fit failed',name,flush=True)
    p=pd.DataFrame(out).sort_values('chi2')
    p.to_csv(prior/'joint.csv',index=False)
    print(p.head(12).round(2).to_string(index=False),flush=True)
def inspect_raw(names,save=False):
    out=[]
    for name in names:
        if stop():return
        a=raw(name)
        print(name,{k:round(v,3) for k,v in a.items() if k!='designation'},flush=True)
        out.append(a)
    pd.DataFrame(out).to_csv(prior/'raw.csv',index=False)
    if save:
        dest=lead/'na6'
        pd.DataFrame(out).to_csv(dest/'individual-fits.csv',index=False)
        pd.read_csv(prior/'joint.csv',dtype={'designation':str}).to_csv(dest/'endpoint-fits.csv',index=False)
if __name__=='__main__':
    if '--compare' in sys.argv:compare()
    if '--raw' in sys.argv:inspect_raw(targets,'--save' in sys.argv)
