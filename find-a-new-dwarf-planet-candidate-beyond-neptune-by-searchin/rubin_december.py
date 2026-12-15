"""Three nights in COSMOS. Test the apparent slow object and estimate the allowed range."""
from rubin_focus import *
from season_fifth import predict
from known import Catalog
from sky import rows
from scipy.spatial import cKDTree

third=171317162412081308
def measure(d):
    a=arc(d)
    a.sig[:]=.12
    st,l,rms,lo,hi=a.grid(nr=1300,nv=41)
    # Show a bound solution near the best-fitting zero radial speed point.
    z=np.geomspace(27.,120.,2400)
    trial,c,errs=a.profile(z,0.)
    sub=negative(trial)
    i=np.argmin(np.where(sub,c,np.inf))
    y=trial[i]
    f=Fit(d.utc,'X05',d.ra,d.dec,.12,epoch=a.epoch)
    u,j,rho=f.evaluate(y,f.t,f.obs)
    err=norm(u-vec(d.ra,d.dec))*AS
    e=elements(y)
    H=np.median(d.V-5*np.log10(e['r']*rho))
    print('profile',lo,hi,'rms',rms,'example zero radial speed',e['r'],'gravity RMS',np.mean(err**2)**.5,'maximum',max(err),'approx H',H,flush=True)
    for r in (lo,e['r'],hi):
        h=d.V.median()-10*np.log10(r)
        print(round(r,3),'approx H',round(h,2),'diameter range',np.round(1329*10**(-h/5)/np.sqrt([.20,.04]),1))
    return a,y

def prior(a,d):
    # Optical ITF rows and selected quick screening at the discovery epoch.
    cat=Catalog()
    r=d.iloc[0]
    print('catalog',cat.near(r.utc,'X05',r.ra,r.dec,3))
    st=profile(a)
    path=area/'old.csv'
    obs=rows()
    window=(obs['mjd']>60250)&(obs['mjd']<61390)&(obs['ra']>128)&(obs['ra']<165)&(obs['dec']>-5)&(obs['dec']<14)
    b=obs[window]
    print('ITF in broad area',len(b),flush=True)
    out=[]
    for day in np.unique(b['mjd'].astype(int)):
        y=b[b['mjd'].astype(int)==day]
        t=np.array([day+.5])
        p=predict(st,tdb(t)-a.epoch,observer(t,'500'))[0][:,0]
        gap,k=cKDTree(p).query(vec(y['ra'],y['dec']))
        for r in y[gap*AS<190.]:
            try:o=observer(np.array([r['mjd']]),r['code'].decode())
            except KeyError:continue
            v=predict(st,tdb(np.array([r['mjd']]))-a.epoch,o)[0][:,0]
            ds=norm(v-vec(r['ra'],r['dec']))*AS
            out.append(dict(name=r['name'].decode(),code=r['code'].decode(),mjd=r['mjd'],ra=r['ra'],dec=r['dec'],mag=r['mag'],sep=min(ds)))
    if len(out):
        z=pd.DataFrame(out).sort_values('sep')
        z.to_csv(path,index=False)
        print('nearby',len(z),z.head(10).round(3).to_string(index=False),flush=True)

def run(live,itf):
    path=saved/'dec-motion-object.csv'
    if live:
        a=local()
        b=a[a.oid.isin(names+[third])]
        b.to_csv(path,index=False)
    d=pd.read_csv(path).sort_values('utc')
    assert d.visit.nunique()==len(d)
    print(d.groupby('oid').agg({'utc':['min','max'],'V':'median','measurement_id':'size','templateflux':'median','reliability':'median'}).round(4).to_string())
    u=d[d.oid!=third]
    p=arc(u)
    p.sig[:]=.12
    s=profile(p)
    for r in d[d.oid==third].itertuples():
        t=np.array([r.utc])
        sky=predict(s,tdb(t)-p.epoch,observer(t,'X05'))[0][:,0]
        print('third night',r.measurement_id,'nearest allowed',min(norm(sky-vec(r.ra,r.dec)))*AS)
    a,y=measure(d)
    if itf:prior(a,d)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    run(a.freeze,a.itf)
